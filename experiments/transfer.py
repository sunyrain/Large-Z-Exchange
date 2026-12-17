"""Self-consistent G2RC, BH76 and SIE4x4 tests and three additional W4-11 controls.

Use python transfer.py --workers 2. See W4.md for data provenance and credit.
"""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from pyscf import dft, gto, lib
from exchange import BY_NAME, configure, Model, MU_PBE
from orbital import configure_orbital, LZ17_TAU, PBE_TAU
from thermochemistry import save, scores, KCAL, SYSTEMS, REACTIONS, stamp
from transfer_data import FILE, HERE

CONTROL = ("RPBE", "PBE-alpha2", "r2SCAN")
METHODS = ("PBE", "LZ17", "LZ17-H", "PBE-H", "LZ17-tau", *CONTROL)
DATA = json.loads(FILE.read_text(encoding="utf-8"))["data"]
DATA["W4"] = dict(systems=SYSTEMS, reactions=REACTIONS)
ALPHA = Model("PBE-alpha2", MU_PBE, .25)
STANDARD = {"PBE": "GGA_X_PBE,GGA_C_PBE", "RPBE": "GGA_X_RPBE,GGA_C_PBE",
            "r2SCAN": "MGGA_X_R2SCAN,MGGA_C_R2SCAN"}


def build(dataset, name, method, basis, grid):
    s = DATA[dataset]["systems"][name]
    c2 = dataset == "W4" and name == "c2"
    charge, spin = s.get("charge", 0), s["twice_spin"]
    mol = gto.M(atom=s["atoms_bohr"], unit="Bohr", charge=charge, spin=spin, basis=basis,
                max_memory=1800, verbose=0, symmetry=c2)
    assert not mol.has_ecp() and mol.nelectron == sum(mol.atom_charges())-charge
    mf = dft.UKS(mol) if spin else dft.RKS(mol)
    mf = mf.density_fit(auxbasis="def2-universal-jfit")
    if method in STANDARD:
        mf.xc = STANDARD[method]
    elif method in {"LZ17-tau", "PBE-tau"}:
        configure_orbital(mf, LZ17_TAU if method == "LZ17-tau" else PBE_TAU)
    else:
        configure(mf, ALPHA if method == ALPHA.name else BY_NAME[method])
    if c2:
        assert mol.groupname == "Dooh"
        mf.irrep_nelec = {"A1g": 4, "A1u": 4, "E1ux": 2, "E1uy": 2}
    mf.chkfile = None
    mf.grids.level = grid
    mf.conv_tol = 1.e-9
    mf.max_cycle = 100
    return mf


def solve(dataset, name, model, basis, grid, cache):
    lib.num_threads(1)
    path = Path(cache)/f"{name}_{model}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    mf = build(dataset, name, model, basis, grid)
    restart = 0
    if dataset == "SIE4x4" and name == "h2o2+_1.75":
        # The separated water dimer cation has a small beta gap. With
        # an ordinary residual tolerance its final diagonalization can
        # amplify the density change. Use a common PBE seed and require
        # a tighter orbital gradient at the same energy tolerance.
        seed = build(dataset, name, "PBE", basis, grid)
        seed.diis_space = 26
        seed.kernel()
        if not seed.converged:
            raise RuntimeError("Unconverged PBE seed")
        mf.diis_space = 26
        mf.conv_tol_grad = 1.e-7
        mf.kernel(dm0=seed.make_rdm1())
        restart = 2
    else:
        mf.kernel()
    if not mf.converged:
        restart += 1
        dm = mf.make_rdm1()
        mf.level_shift = .35
        mf.max_cycle = 160
        mf.kernel(dm0=dm)
        dm = mf.make_rdm1()
        mf.level_shift = 0.
        mf.kernel(dm0=dm)
    if not mf.converged:
        raise RuntimeError(f"Unconverged {dataset}, {name}, {model}")
    dm = np.asarray(mf.make_rdm1())
    density = dm.sum(0) if dm.ndim == 3 else dm
    error = abs(np.sum(density*mf.get_ovlp()) - mf.mol.nelectron)
    energy = mf.energy_tot(dm=dm)
    if not np.isfinite(energy) or error > 1.e-7 or abs(energy-mf.e_tot) > 1.e-7:
        raise ArithmeticError(f"SCF consistency failure {name}, {model}")
    spin = mf.mol.spin
    gap = ""
    if dataset == "W4" and name == "c2":
        occ = mf.mo_occ > 0
        gap = float(np.min(mf.mo_energy[~occ])-np.max(mf.mo_energy[occ]))
    row = dict(system=name, model=model, basis=basis, grid=grid, density_fit=1,
               twice_spin=spin, S2=float(mf.spin_square()[0]) if spin else 0.,
               electrons=mf.mol.nelectron, nbf=mf.mol.nao, cycles=int(mf.cycles),
               restart=restart, converged=int(mf.converged), C2_gap_Ha=gap,
               charge_error=float(error), total_Ha=float(energy))
    path.with_suffix(".tmp").write_text(json.dumps(row), encoding="utf-8")
    path.with_suffix(".tmp").replace(path)
    return row


def reactions(dataset, rows, methods):
    table, summary = [], []
    energy = {(r["system"], r["model"]): float(r["total_Ha"]) for r in rows}
    for key, d in DATA[dataset]["reactions"].items():
        row = dict(system=key, reference_kcal_mol=d["kcal_mol"])
        for method in methods:
            row[method] = KCAL*sum(v*energy[k, method] for k, v in d["terms"].items())
        table.append(row)
    for method in methods:
        err = np.array([r[method]-r["reference_kcal_mol"] for r in table])
        worst = int(np.argmax(abs(err)))
        summary.append(dict(model=method, cases=len(err), mean=err.mean(), mae=np.mean(abs(err)),
                            median_abs=np.median(abs(err)), rms=np.sqrt(np.mean(err**2)),
                            worst=table[worst]["system"], worst_error=err[worst]))
    return table, summary


def run(dataset, workers, dense=False):
    models = CONTROL if dataset == "W4" else METHODS
    basis, grid = ("def2-tzvp" if dataset == "W4" else "def2-tzvpd"), 3
    tag = "w4_controls" if dataset == "W4" else dataset.lower()
    if dense:
        if dataset != "BH76":
            raise ValueError("The dense-grid test is defined for BH76 only.")
        models = ("PBE", "LZ17-H", "PBE-H", "LZ17-tau", "PBE-tau", "RPBE", "r2SCAN")
        grid = 5
        tag = "bh76_dense"
    token = sha256(Path(__file__).read_bytes()+stamp().encode()+FILE.read_bytes())
    cache = HERE.parent/"build"/"transfer"/token.hexdigest()[:16]/tag
    cache.mkdir(exist_ok=True, parents=True)
    systems = DATA[dataset]["systems"]
    ids = sorted(systems, key=lambda s: (-len(systems[s]["atoms_bohr"]), s))
    print(f"{dataset} {basis}, {len(ids)} systems, {len(models)} models", flush=True)
    rows, failures = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(solve, dataset, name, model, basis, grid, cache): (name, model)
                for name in ids for model in models}
        for i, job in enumerate(as_completed(jobs), 1):
            try:
                rows.append(job.result())
            except Exception as ex:
                failures.append((jobs[job], repr(ex)))
                print("Failed", failures[-1], flush=True)
            if i % 50 == 0 or i == len(jobs):
                print(i, "/", len(jobs), "finished", flush=True)
    if failures:
        return failures
    rows.sort(key=lambda x: (x["system"], models.index(x["model"])))
    if dataset == "W4":
        table, stats = scores(rows, models, list(REACTIONS))
    else:
        table, stats = reactions(dataset, rows, models)
    save(HERE/(tag+"_scf.csv"), rows)
    suffix = "_atomization.csv" if dataset == "W4" else "_energies.csv"
    save(HERE/(tag+suffix), table)
    save(HERE/(tag+"_summary.csv"), stats)
    for r in stats:
        print(dataset, r["model"], round(r["mae"], 4), "kcal/mol", flush=True)
    return []


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, default=2)
    cli.add_argument("--sets", choices=list(DATA), nargs="+", default=list(DATA))
    cli.add_argument("--dense", action="store_true", help="Use level 5 and include PBE-tau for BH76.")
    args = cli.parse_args()
    if args.dense and args.sets != ["BH76"]:
        cli.error("--dense requires --sets BH76.")
    failures = {s: failed for s in args.sets if (failed := run(s, args.workers, args.dense))}
    if failures:
        raise RuntimeError(failures)
