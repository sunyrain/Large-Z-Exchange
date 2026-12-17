"""Frozen Hartree–Fock comparison on fixed spin densities. See PROTOCOL.md."""
import argparse
import csv
from pathlib import Path
import numpy as np
from pyscf import dft, scf, lib
from exchange import MODELS, PBE, PBESOL
from orbital import ORBITAL
from response import LZ17_R
from systems import ALL_MOLECULES, BASIS, CLOSED, MOLECULES, SYSTEMS, TRANSFER, atomization, molecule

HERE = Path(__file__).resolve().parent


def save(filename, data):
    with (HERE/filename).open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, data[0], lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def determinant(mol):
    mf = scf.UHF(mol) if mol.spin else scf.RHF(mol)
    mf.conv_tol = 1.e-11
    mf.max_cycle = 120
    mf.chkfile = None
    energy = mf.kernel()
    if not mf.converged:
        raise RuntimeError("Unconverged HF reference")
    dm = np.asarray(mf.make_rdm1())
    spin_dm = dm if mol.spin else np.stack([dm/2, dm/2])
    j, k = mf.get_jk(mol, dm)
    # An independent direct/exchange split. The restricted density includes both spins.
    direct = j.sum(axis=0) if mol.spin else j
    total_dm = spin_dm.sum(axis=0)
    reference = -np.sum(k*dm)*(.5 if mol.spin else .25)
    nonexchange = mol.energy_nuc() + np.sum(total_dm*(mf.get_hcore()+.5*direct))
    overlap = mf.get_ovlp()
    assert abs(nonexchange + reference - energy) < 5.e-8
    assert np.allclose(spin_dm@overlap@spin_dm, spin_dm, rtol=0, atol=2.e-8)
    assert np.allclose(np.einsum("sij,ij->s", spin_dm, overlap), mol.nelec, rtol=0, atol=1.e-8)
    return dm, dict(e_hf=energy, twice_spin=mol.spin, S2=mf.spin_square()[0], Fock=reference)


def integrate(mol, dm, level, orbital=ORBITAL):
    grids = dft.gen_grid.Grids(mol)
    grids.level = level
    grids.build()
    spin = int(bool(mol.spin))
    energies = {model.name: 0. for model in MODELS+orbital}
    charges = np.zeros(2)
    check = {PBE.name: ("GGA_X_PBE", 0.), PBESOL.name: ("GGA_X_PBE_SOL", 0.)}
    for start in range(0, len(grids.weights), 4096):
        sl = slice(start, start+4096)
        w = grids.weights[sl]
        ao = dft.numint.eval_ao(mol, grids.coords[sl], deriv=1)

        def fields(mat):
            return dft.numint.eval_rho(mol, ao, mat, xctype="MGGA", hermi=1, with_lapl=False)

        if spin:
            rho = np.stack([fields(d) for d in dm])
            n = rho[:, 0].sum(axis=0)
            charges += rho[:, 0]@w
        else:
            rho = fields(dm)
            n = rho[0]
            charges += n@w/2
        for model in orbital:
            energies[model.name] += model.grid(rho, spin)[0]@w
        rho = rho[..., :4, :]
        for model in MODELS:
            energies[model.name] += model.grid(rho, spin)[0]@w
        for label, (code, energy) in check.items():
            exc = dft.libxc.eval_xc(code, rho, spin=spin, deriv=0)[0]
            check[label] = code, energy + (exc*n)@w
    norm = np.max(np.abs(charges - mol.nelec))
    difference = max(abs(energies[label]-en) for label, (_, en) in check.items())
    assert norm < 2.e-5, (mol.atom, norm)
    assert difference < 2.e-8, (mol.atom, difference)
    return dict(points=len(grids.weights), charge_error=norm, libxc_error=difference, **energies)


def compare(rows, orbital=ORBITAL):
    names = ["Fock"] + [model.name for model in MODELS+orbital]
    cases = {row["system"]: row for row in rows}
    assert set(cases) == set(SYSTEMS)
    table = []
    for name in ALL_MOLECULES:
        item = dict(system=name, basis=rows[0]["basis"], grid=rows[0]["grid"])
        for label in names:
            item[label] = atomization({k: v[label] for k, v in cases.items()}, name)
        table.append(item)
    results = []
    for group, selected in (("atoms", [cases[k] for k in CLOSED]),
                            ("molecules", [cases[k] for k in MOLECULES]),
                            ("atomization", [r for r in table if r["system"] in MOLECULES]),
                            ("transfer_molecules", [cases[k] for k in TRANSFER]),
                            ("transfer_atomization", [r for r in table if r["system"] in TRANSFER])):
        for label in names[1:]:
            diff = np.array([case[label]-case["Fock"] for case in selected])*1000
            worst = np.argmax(abs(diff))
            results.append(dict(group=group, basis=rows[0]["basis"], grid=rows[0]["grid"],
                                model=label, n=len(selected), mean_mHa=diff.mean(),
                                mae_mHa=abs(diff).mean(), rms_mHa=np.sqrt(np.mean(diff**2)),
                                max_mHa=abs(diff[worst]), worst=selected[worst]["system"]))
    return table, results


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--basis", choices=(BASIS, "def2-qzvp"), default=BASIS)
    cli.add_argument("--grids", nargs="+", type=int, default=[3, 5])
    cli.add_argument("--threads", type=int, default=4)
    cli.add_argument("--response",action="store_true",help="Include LZ17-R and write separate tables.")
    args = cli.parse_args()
    orbital = ORBITAL+(LZ17_R,) if args.response else ORBITAL
    lib.num_threads(args.threads)
    panel = {level: [] for level in args.grids}
    for name in SYSTEMS:
        mol = molecule(name, args.basis)
        dm, energies = determinant(mol)
        for level in panel:
            results = integrate(mol, dm, level, orbital)
            panel[level].append(dict(system=name, basis=args.basis, grid=level,
                                     orbitals=mol.nao, **energies, **results))
        print(name, round(energies["Fock"], 8), flush=True)
    for level, rows in panel.items():
        tag = f"{args.basis.removeprefix('def2-')}_grid{level}"
        atomizations, metrics = compare(rows, orbital)
        if args.response:
            tag = "response_"+tag
        save(f"exchange_{tag}.csv", rows)
        save(f"atomization_{tag}.csv", atomizations)
        save(f"errors_{tag}.csv", metrics)
        for row in metrics:
            print(tag, row["group"], row["model"], round(row["mae_mHa"], 4))


if __name__ == "__main__":
    main()
