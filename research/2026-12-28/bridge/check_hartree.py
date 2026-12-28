"""Numerical stress test for the local radial field in Constrained-Nuclear-Bridge.

This finite-box, mass-lumped, radial Hartree approximation is a numerical
diagnostic. It does not evaluate physical exchange, solve the constrained
pair problem or certify an asymptotic constant. Use Python 3.10+ with NumPy
and SciPy. No network calls. Default mode reads the supplied table.
"""
from __future__ import annotations
import argparse
import csv
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
TABLE = HERE / "hartree.csv"
CHARGES = (18, 54, 118, 248, 500, 900, 2000)
GRIDS = ((720, 60), (1440, 60), (2880, 60), (2880, 120))
GAP_TOL = 3.0e-10


def solve(charge, nodes, outer):
    """Optimize the discrete convex Hartree functional by linear minimization.

    The decision is a radial Pauli contraction of trace at most charge.
    A column stores its radial masses and one-body energy. The algorithm
    minimizes over convex combinations of retained columns after every
    spectral solve. The last linearized gap is recomputed on the resulting
    density. It tests optimization error on this grid, not grid convergence.
    """
    x = np.linspace(0.0, 1.0, nodes + 2)
    length = outer * charge**(2/3)
    mesh = np.expm1(np.log1p(length) * x)
    r, dr = mesh[1:-1], np.diff(mesh)
    weights = (dr[:-1] + dr[1:]) / 2
    kinetic = (1/dr[:-1] + 1/dr[1:]) / (2*weights)
    off = -0.5 / (dr[1:-1] * np.sqrt(weights[1:]*weights[:-1]))

    def field(p):
        return (np.cumsum(p)/r + np.cumsum((p/r)[::-1])[::-1] - p/r) / charge

    def linear(v):
        # Angular momenta with l(l+1) >= max_j 2 r_j (1-r_j V_j)
        # have nonnegative effective potential and no negative eigenvalue.
        threshold = np.max(2*r*(1-r*v))
        lmax = int(np.sqrt(max(0.0, threshold)))
        assert (lmax+1)*(lmax+2) > threshold
        levels = []
        for ell in range(lmax+1):
            diag = kinetic + v - 1/r + (ell*(ell+1)/2)/r**2
            vals, vec = eigh_tridiagonal(
                diag, off, select="v", select_range=(-2.0, 0.0),
                lapack_driver="stebz", tol=1.e-13, check_finite=False,
            )
            if ell == 0:
                # The l=0 ground level bounds every channel from below.
                lo = eigh_tridiagonal(
                    diag, off, select="i", select_range=(0, 0),
                    eigvals_only=True, lapack_driver="stebz", tol=1.e-12,
                    check_finite=False,
                )[0]
                assert lo > -2.
            for i, value in enumerate(vals):
                levels.append((value, ell, i, vec[:, i]**2))

        q = np.zeros_like(r)
        remaining = charge
        mu, summed = 0., 0.
        for value, ell, i, prob in sorted(levels, key=lambda a: a[:3]):
            if remaining == 0:
                break
            mult = min(remaining, 2*(2*ell+1))
            q += mult * prob
            summed += mult * value
            remaining -= mult
            mu = float(value)
        if remaining:
            mu = 0.
        assert abs(q.sum() - (charge-remaining)) < 1.e-9
        return summed - v @ q, q, mu

    # Initial potential affects the iteration only. The accepted state must
    # pass the linearized-gap check for its own field.
    trial = (1 - (1 + r/(2*charge**(2/3)))**(-3))/r
    energy, p, mu = linear(trial)
    masses = p[None, :].copy()
    energies = np.array([energy])
    mixture = np.ones(1)
    for step in range(1, 101):
        v = field(p)
        energy_q, q, mu = linear(v)
        gap = float(energy - energy_q + v @ (p-q))
        if gap <= GAP_TOL:
            assert gap > -2.e-9
            assert -1.e-9 <= p.sum() <= charge+1.e-9
            if p.sum() < charge - 1.e-5:
                mu = 0.
            return r, p, mu, gap, step
        masses = np.vstack((masses, q))
        energies = np.append(energies, energy_q)
        mixture = np.append(mixture, 0.)
        # Correct the combination on the current face. Drop constraints as
        # the straight line to the affine minimizer hits the simplex walls.
        for _ in range(len(mixture)):
            if len(mixture) == 1:
                break
            basis = masses[1:] - masses[0]
            potentials = np.array([field(row) for row in basis])
            hessian = basis @ potentials.T
            gradient = energies[1:] - energies[0] + basis @ field(masses[0])
            y = np.linalg.lstsq(hessian, -gradient, rcond=1.e-13)[0]
            candidate = np.r_[1-y.sum(), y]
            if candidate.min() >= 0:
                mixture = candidate
                break
            delta = candidate-mixture
            down = delta < 0.
            lam = min(1., np.min(-mixture[down]/delta[down]))
            mixture += lam * delta
            keep = mixture > 1.e-12
            mixture = mixture[keep]
            mixture /= mixture.sum()
            masses, energies = masses[keep], energies[keep]
        energy = mixture @ energies
        p = mixture @ masses
    raise RuntimeError(f"Grid gap not reached at Z={charge}, n={nodes}, outer={outer}")


def diagnose(charge, nodes, outer):
    r, mass, mu, gap, steps = solve(charge, nodes, outer)
    radius = charge**0.5
    h = radius**(-0.5)
    eps = radius / charge**(2/3)
    x, q = r/radius, mass/charge
    grid = np.arange(60, 181, dtype=float)/100.
    v = (q[:, None]/np.maximum(x[:, None], grid[None, :])).sum(axis=0) - radius*mu
    v0 = v[40]
    slope = -np.interp(1., x, np.cumsum(q) - q/2)

    def rhs(t, y):
        u, w = y
        k2 = 2*(1/t-u)
        if k2 <= 0:
            raise ArithmeticError("Outside the positive local speed chart")
        return [w, -2*w/t - 4/(3*np.pi)*eps**1.5*k2**1.5]

    def segment(points):
        result = solve_ivp(rhs, (1., points[-1]), [v0, slope], t_eval=points,
                           method="DOP853", atol=1.e-13, rtol=1.e-12)
        assert result.success
        return result.y[0]

    model = np.r_[segment(grid[:41][::-1])[::-1], segment(grid[40:])[1:]]
    harmonic = v0 + slope*(1-1/grid)
    err = [float(np.max(np.abs(v-a))/h) for a in (v0, harmonic, model)]
    assert 0 < err[2] < err[1] < err[0]
    row = {
        "Z":charge, "nodes":nodes, "outer":outer, "linear_solves":steps+1,
        "trace":mass.sum(), "mu":mu, "gap":gap, "epsilon_over_h":eps/h,
        "minimum_speed_squared":2*min(1/grid-model),
        "constant_over_h":err[0], "harmonic_over_h":err[1],
        "ode_over_h":err[2], "ode_over_h_epsilon_3_2":err[2]/eps**1.5,
    }
    return row, (v-model)/h


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true", help="regenerate the CSV")
    args = parser.parse_args()
    rows = []
    print("Finite-box radial Hartree diagnostic at R=sqrt(Z), x in [0.60,1.80].")
    print("Z    trace       constant/h   harmonic/h    ode/h       grid_delta   box_delta")
    max_gap = 0.
    for charge in CHARGES:
        results = [diagnose(charge, n, box) for n, box in GRIDS]
        rows.extend(r for r, _ in results)
        row = results[2][0]
        residual = [v for _,v in results]
        grid_err = max(abs(residual[1]-residual[2]))
        box_err = max(abs(residual[2]-residual[3]))
        assert grid_err < .08*row["ode_over_h"]
        assert box_err < .08*row["ode_over_h"]
        print(f"{charge:<4} {row['trace']:10.5f}  {row['constant_over_h']:.6e} "
              f"{row['harmonic_over_h']:.6e} {row['ode_over_h']:.6e} "
              f"{grid_err:.5e}  {box_err:.5e}")
        max_gap = max(max_gap, max(abs(r["gap"]) for r, _ in results))
    print(f"Maximum absolute discrete linearized gap = {max_gap:.4e}")
    print("Trace cap is Z. A smaller discrete trace is allowed in the Hartree reference.")
    if args.write:
        with TABLE.open("w", newline="", encoding="utf-8") as fp:
            writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: v if isinstance(v, int) else f"{v:.12e}"
                                 for k,v in row.items()})
        print(f"Wrote {len(rows)} rows.")
    else:
        with TABLE.open(encoding="utf-8", newline="") as fp:
            ref = list(csv.DictReader(fp))
        assert len(ref) == len(rows)
        for expected, got in zip(ref, rows):
            for key in ("Z", "nodes", "outer"):
                assert got[key] == int(expected[key])
            for key in ("constant_over_h", "harmonic_over_h", "ode_over_h"):
                assert np.isclose(got[key],float(expected[key]),rtol=.005,atol=5.e-6)
        print(f"Checked {len(rows)} rows against hartree.csv.")
    print("PASS. Floating-point diagnostics, not interval bounds or an asymptotic test.")


if __name__ == "__main__":
    main()
