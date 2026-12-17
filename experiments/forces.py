"""Check nuclear derivatives and locate minima of eight diatomic energy curves.

All input distances sent to PySCF and all derivatives use bohr. The tabulated
spectroscopic re data (angstrom) and source links are described in BONDS.md.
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
from scipy.optimize import brentq
from pyscf import dft, gto, lib
from pyscf.data.nist import BOHR
from exchange import configure, LZ17_H, PBE_H
from orbital import configure_orbital, LZ17_TAU, PBE_TAU
from thermochemistry import stamp, save, HERE

# The root brackets are independent of the reference values below.
SPECIES = {"H2": ("H", "H", 0, 1.25, 1.65), "HF": ("H", "F", 0, 1.55, 2.00),
           "N2": ("N", "N", 0, 1.90, 2.35), "CO": ("C", "O", 0, 1.90, 2.38),
           "OH": ("O", "H", 1, 1.65, 2.05), "F2": ("F", "F", 0, 2.45, 3.05),
           "LiH": ("Li", "H", 0, 2.70, 3.36), "HCl": ("H", "Cl", 0, 2.18, 2.68)}
EXPERIMENT = {"H2": .74144, "HF": .916808, "N2": 1.097685, "CO": 1.128323,
              "OH": .96966, "F2": 1.41193, "LiH": 1.5957, "HCl": 1.274552}
GGA = {m.name: m for m in [LZ17_H, PBE_H]}
META = {m.name: m for m in [LZ17_TAU, PBE_TAU]}
STANDARD = {"PBE": "GGA_X_PBE,GGA_C_PBE", "r2SCAN": "MGGA_X_R2SCAN,MGGA_C_R2SCAN"}
MODELS = ("PBE", *GGA, *META, "r2SCAN")


def calculation(system, model, distance, derivative=True):
    a, b, spin, _, _ = SPECIES[system]
    mol = gto.M(atom=[(a, (0., 0., 0.)), (b, (0., 0., distance))],
                basis="def2-tzvp", unit="Bohr", spin=spin, max_memory=1200, verbose=0,
                symmetry="C2v" if system == "OH" else False)
    mf = dft.UKS(mol) if spin else dft.RKS(mol)
    if system == "OH":
        # Keep a single real component of the degenerate ground-state pi hole
        # throughout the bond scan, with the molecular axis along z.
        mf.irrep_nelec = {"A1": (3, 3), "B1": (1, 1), "B2": (1, 0)}
    if model in GGA:
        configure(mf, GGA[model])
    elif model in META:
        configure_orbital(mf, META[model])
    else:
        mf.xc = STANDARD[model]
    mf.chkfile = None
    mf.conv_tol = 1.e-12
    mf.conv_tol_grad = 3.e-7
    mf.max_cycle = 120
    mf.grids.level = 4
    mf.kernel()
    if not mf.converged:
        raise RuntimeError((system, model, distance, "unconverged"))
    if not derivative:
        return mf.e_tot
    grad = mf.nuc_grad_method()
    grad.grid_response = True
    g = grad.kernel()
    translation = float(np.linalg.norm(g.sum(axis=0)))
    assert translation < 2.e-6, (system, model, translation)
    return float(mf.e_tot), float(g[1, 2]), translation, float(mf.spin_square()[0]) if spin else 0.


def solve(system, model, cache):
    lib.num_threads(1)
    file = Path(cache)/f"{system}_{model}.json"
    if file.exists():
        return json.loads(file.read_text(encoding="utf-8"))
    *_, a, b = SPECIES[system]
    test = .25*a+.75*b
    h = .0002
    samples = {}

    def slope(x):
        if x not in samples:
            samples[x] = calculation(system, model, x)
        return samples[x][1]

    analytic = slope(test)
    eplus, eminus = (calculation(system, model, test+s*h, False) for s in (1, -1))
    finite = (eplus-eminus)/(2*h)
    discrepancy = abs(finite-analytic)
    if discrepancy > 2.e-5:
        raise ArithmeticError((system, model, analytic, finite, discrepancy))
    assert slope(a) < 0 < slope(b)
    root = brentq(slope, a, b, xtol=1.e-7)
    grad = slope(root)
    r = .001
    curv = (slope(root+r)-slope(root-r))/(2*r)
    assert curv > 0 and abs(grad) < 2.e-6
    row = dict(system=system, model=model, basis="def2-tzvp", grid=4, test_bohr=test,
               finite_step_bohr=h, gradient_Ha_bohr=analytic, finite_Ha_bohr=finite,
               discrepancy=discrepancy, translation=max(s[2] for s in samples.values()),
               minimum_bohr=root, re_A=root*BOHR, reference_A=EXPERIMENT[system],
               error_A=root*BOHR-EXPERIMENT[system], energy_Ha=samples[root][0],
               residual_Ha_bohr=grad, curvature_Ha_bohr2=curv, S2=samples[root][3],
               scf_points=len(samples)+2)
    file.with_suffix(".tmp").write_text(json.dumps(row), encoding="utf-8")
    file.with_suffix(".tmp").replace(file)
    return row


def main(workers):
    token = sha256(Path(__file__).read_bytes()+stamp().encode()).hexdigest()[:16]
    cache = HERE.parent/"build"/"forces"/token
    cache.mkdir(parents=True, exist_ok=True)
    rows, errors = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(solve, system, model, cache): (system, model)
                for system in SPECIES for model in MODELS}
        for job in as_completed(jobs):
            try:
                r = job.result()
                rows.append(r)
                print(r["system"], r["model"], round(r["re_A"], 6), r["discrepancy"], flush=True)
            except Exception as ex:
                errors.append((jobs[job], repr(ex)))
                print("Failed", errors[-1], flush=True)
    if errors:
        raise RuntimeError(errors)
    rows.sort(key=lambda x: (list(SPECIES).index(x["system"]), MODELS.index(x["model"])))
    save(HERE/"forces.csv", rows)
    stats = []
    for model in MODELS:
        selection = [r for r in rows if r["model"] == model]
        err = np.array([r["error_A"] for r in selection])
        stats.append(dict(model=model, cases=len(err), mean_A=err.mean(), mae_A=np.mean(abs(err)),
                          rms_A=np.sqrt(np.mean(err**2)), max_A=np.max(abs(err)),
                          max_gradient_error=max(r["discrepancy"] for r in selection),
                          max_residual=max(abs(r["residual_Ha_bohr"]) for r in selection)))
    save(HERE/"force_summary.csv", stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    main(parser.parse_args().workers)
