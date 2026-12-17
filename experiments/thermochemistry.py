"""Self-consistent exchange variants with fixed PBE correlation on W4-11.

See W4.md for attribution, protocol and limitations. Restartable Windows/Linux
processes each run one geometry and method. No external executable is needed.
"""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import pyscf
from pyscf import dft, gto, lib
from exchange import BY_NAME, configure
from orbital import ORBITAL, configure_orbital
from w4_data import load, REFERENCE

HERE = Path(__file__).resolve().parent
KCAL = 627.509474
GGA = ("PBE", "LZ17", "LZ17-H", "PBE-H", "GE2-H", "PBEsol")
META = {m.name: m for m in ORBITAL}
MODELS = (*GGA, "LZ17-tau", "PBE-tau", "GE2-tau")
SYSTEMS, REACTIONS = load()


def configure_scf(name, model, basis, grid, fit):
    data = SYSTEMS[name]
    mol = gto.M(atom=data["atoms_bohr"], spin=data["twice_spin"], unit="Bohr", basis=basis,
                max_memory=2400, charge=0, verbose=0, symmetry=(name == "c2"))
    if mol.has_ecp() or mol.nelectron != sum(mol.atom_charges()):
        raise ValueError("Expected a neutral all-electron calculation.")
    mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
    if fit:
        mf = mf.density_fit(auxbasis="def2-universal-jfit")
    if model == "PBE":
        mf.xc = "GGA_X_PBE,GGA_C_PBE"
    elif model == "PBEsol":
        mf.xc = "GGA_X_PBE_SOL,GGA_C_PBE"
    elif model in META:
        configure_orbital(mf, META[model])
    else:
        configure(mf, BY_NAME[model])
    if name == "c2":
        # Follow the same closed-shell 1-Sigma-g+ occupation for all methods.
        # The lowest empty sigma and occupied pi pair can invert in a GGA.
        assert mf.mol.groupname == "Dooh"
        mf.irrep_nelec = {"A1g": 4, "A1u": 4, "E1ux": 2, "E1uy": 2}
    mf.chkfile = None
    mf.grids.level = grid
    mf.conv_tol = 1.e-9
    mf.max_cycle = 100
    return mf


def solve(name, model, basis, grid, fit, cache):
    lib.num_threads(1)
    path = Path(cache)/f"{name}_{model}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    mf = configure_scf(name, model, basis, grid, fit)
    mf.kernel()
    rescue = False
    if not mf.converged:
        # A shifted calculation supplies only a restart density. Final energies
        # below are always from unshifted iterations with the original tolerance.
        rescue = True
        dm = mf.make_rdm1()
        mf.level_shift = .35
        mf.max_cycle = 160
        mf.kernel(dm0=dm)
        dm = mf.make_rdm1()
        mf.level_shift = 0.
        mf.kernel(dm0=dm)
    if not mf.converged:
        raise RuntimeError(f"SCF did not converge for {name} with {model}.")
    dm = np.asarray(mf.make_rdm1())
    density = dm.sum(0) if dm.ndim == 3 else dm
    error = abs(np.sum(density*mf.get_ovlp()) - mf.mol.nelectron)
    energy = mf.energy_tot(dm=dm)
    if (not np.isfinite(energy) or error > 1.e-7 or abs(energy-mf.e_tot) > 1.e-7):
        raise ArithmeticError(f"SCF consistency failure for {name} with {model}.")
    spin = mf.mol.spin
    gap = ""
    if name == "c2":
        occ = mf.mo_occ > 0
        gap = float(np.min(mf.mo_energy[~occ])-np.max(mf.mo_energy[occ]))
    row = dict(system=name, model=model, basis=basis, grid=grid, density_fit=int(fit),
               twice_spin=spin, S2=float(mf.spin_square()[0]) if spin else 0.,
               electrons=mf.mol.nelectron, nbf=mf.mol.nao, cycles=int(mf.cycles),
               restart=int(rescue), converged=int(mf.converged), C2_gap_Ha=gap,
               charge_error=float(error), total_Ha=float(energy))
    path.with_suffix(".tmp").write_text(json.dumps(row), encoding="utf-8")
    path.with_suffix(".tmp").replace(path)
    return row


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def scores(rows, models, subset):
    energies = {(r["system"], r["model"]): float(r["total_Ha"]) for r in rows}
    results, summary = [], []
    for name in subset:
        ref = REACTIONS[name]
        row = dict(system=name, reference_kcal_mol=ref["kcal_mol"])
        for model in models:
            atoms = sum(n*energies[atom, model] for atom, n in ref["products"].items())
            row[model] = (atoms-energies[name, model])*KCAL
        results.append(row)
    for model in models:
        err = np.array([r[model]-r["reference_kcal_mol"] for r in results])
        worst = int(np.argmax(abs(err)))
        summary.append(dict(model=model, cases=len(err), mean=err.mean(), mae=np.mean(abs(err)),
                            median_abs=np.median(abs(err)), rms=np.sqrt(np.mean(err**2)),
                            worst=results[worst]["system"], worst_error=err[worst]))
    return results, summary


def stamp():
    h = sha256()
    for path in (REFERENCE, Path(__file__), HERE/"exchange.py", HERE/"orbital.py"):
        h.update(path.read_bytes())
    h.update(f"{pyscf.__version__}/{dft.libxc.__version__}".encode())
    return h.hexdigest()[:16]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, default=4)
    cli.add_argument("--models", nargs="+", choices=MODELS, default=list(MODELS))
    cli.add_argument("--subset", nargs="+", choices=list(REACTIONS))
    cli.add_argument("--basis", default="def2-tzvp", choices=["def2-tzvp", "def2-qzvp"])
    cli.add_argument("--grid", type=int, default=3)
    cli.add_argument("--direct", action="store_true", help="Compute the Coulomb term without fitting.")
    cli.add_argument("--tag", help="Output suffix required for non-default comparisons.")
    args = cli.parse_args()
    if not args.tag and (args.subset or args.models != list(MODELS) or args.grid != 3
                         or args.basis != "def2-tzvp" or args.direct):
        cli.error("Use --tag NAME to keep secondary calculations separate.")
    tag = "w4" if not args.tag else "w4_"+args.tag
    if not tag.replace("_", "").isalnum():
        cli.error("The tag must contain letters, numbers or underscores only.")
    cache = HERE.parent/"build"/"w4"/stamp()/f"{args.basis}_{args.grid}_{int(args.direct)}"
    cache.mkdir(parents=True, exist_ok=True)
    subset = args.subset or list(REACTIONS)
    required = set(subset).union(*(REACTIONS[s]["products"] for s in subset))
    systems = sorted(required, key=lambda s: (-len(SYSTEMS[s]["atoms_bohr"]), s))
    print(f"{tag}: {len(systems)} systems, {len(args.models)} methods, {len(subset)} reactions.",
          flush=True)
    rows, errors = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = {pool.submit(solve, name, method, args.basis, args.grid, not args.direct, cache):
                (name, method) for name in systems for method in args.models}
        for i, job in enumerate(as_completed(jobs), 1):
            try:
                rows.append(job.result())
            except Exception as ex:
                errors.append((jobs[job], repr(ex)))
                print("Failed", errors[-1], flush=True)
            if i % 25 == 0 or i == len(jobs):
                print(i, "/", len(jobs), "finished", flush=True)
    if errors:
        raise RuntimeError(errors)
    rows.sort(key=lambda r: (r["system"], args.models.index(r["model"])))
    compare, summary = scores(rows, args.models, subset)
    save(HERE/(tag+"_scf.csv"), rows)
    save(HERE/(tag+"_atomization.csv"), compare)
    save(HERE/(tag+"_summary.csv"), summary)
    for line in summary:
        print(line["model"], "MAE", round(line["mae"], 3), "kcal/mol", flush=True)


if __name__ == "__main__":
    main()
