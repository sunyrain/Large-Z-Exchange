"""Test the radial initial-value approximation from the nuclear value.

The finite-box Hartree optimizer is reused from the fourth working addendum,
check_hartree.py. This script instead starts the new nonlinear equation at
radius zero, tests its Volterra form by independent quadrature and evaluates
the uniform field error on a radial mesh through D=Z**(7/12). The charge and
radius choices are finite examples. They do not meet asymptotic log cutoffs.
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
TABLE = HERE / "origin.csv"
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


def model(u0, Z, t):
    """With r=t^2, solve U''+3 U'/t=-(2c/t) (1-t^2 U)^(3/2)."""
    c = 16*np.sqrt(2)/(3*np.pi*Z)
    slope = -2*c/3
    start = 1.e-6

    def rhs(x, y):
        v, w = y
        chart = 1-x*x*v
        assert chart > 0
        return w, -(3*w + 2*c*chart**1.5)/x

    ivp = solve_ivp(rhs, (start, t[-1]), (u0+slope*start, slope),
                    method="DOP853", atol=5.e-15, rtol=2.e-12, dense_output=True)
    assert ivp.success

    def values(x):
        shape = x.shape
        v = ivp.sol(np.maximum(x, start).ravel())[0].reshape(shape)
        return np.where(x < start, u0+slope*x, v)

    # Independent test of the undifferentiated integral equation. On replacing
    # r by t^2 and the integration variable by (t*z)^2 the singularity cancels.
    vt = values(t)
    z,w = np.polynomial.legendre.leggauss(64)
    z = (z+1)/2
    q = t[:, None]*z
    g = 1-q*q*values(q)
    assert np.min(g) > 0.
    result = u0-c*t*((g**1.5) @ ((1-z*z)*w/2))
    assert np.max(abs(vt-result)) < 1.e-10
    return vt, float(np.max(abs(vt-result)))


def diagnose(Z, n, outer):
    r, mass, mu, gap, steps = solve(Z, n, outer)
    D = Z**(7/12)
    t = np.linspace(0., np.sqrt(D), 257)
    # Potential, including -mu, of the discrete radial shells. Search and
    # two cumulative sums also evaluate the origin without division by zero.
    j = np.searchsorted(r, t*t, side="right")
    inner = np.r_[0., np.cumsum(mass)][j]/np.maximum(t*t, r[0])
    outer_part = np.r_[np.cumsum((mass/r)[::-1])[::-1], 0.][j]
    v = (inner+outer_part)/Z - mu
    assert abs(v[0] - np.sum(mass/r)/Z + mu) < 2.e-14
    u, residual = model(v[0], Z, t)
    err = v-u
    factor = D**1.5  # Write D V(Dx) in units of the local h=D^(-1/2).
    c_error = max(abs(v-v[0]))*factor
    u_error = max(abs(err))*factor
    assert np.isfinite(err).all()
    assert abs(err[0])<1.e-14 and min(1-t*t*u)>0.
    row = dict(Z=Z, nodes=n, outer=outer, trace=mass.sum(), gap=gap, mu=mu,
               D=D, origin=v[0], last_value=v[-1], last_model=u[-1],
               min_one_minus_ru=np.min(1-t*t*u), constant_over_h=c_error,
               model_over_h=u_error, Z_sup_error=Z*max(abs(err)),
               volterra_residual=residual)
    return row, err*factor


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate origin.csv")
    args = parser.parse_args()
    rows = []
    print("Discrete radial Hartree field with trace cap Z. Origin data only.")
    print("D=Z^(7/12), 257 observation radii, uniform spacing in sqrt(r).")
    print("Z     V(0)          constant/h     model/h        Z*sup_err    grid_delta   box_delta")
    for Z in CHARGES:
        results = [diagnose(Z,n,box) for n,box in GRIDS]
        rows.extend(row for row,_ in results)
        row = results[2][0]
        residual = [v for _,v in results]
        mesh = max(abs(residual[1]-residual[2]))
        box = max(abs(residual[2]-residual[3]))
        print(f"{Z:<4}  {row['origin']:.7e}  {row['constant_over_h']:.7e}  "
              f"{row['model_over_h']:.7e}  {row['Z_sup_error']:.6e}  "
              f"{mesh:.4e}   {box:.4e}")
        assert mesh < .05*row["model_over_h"]
        assert box < .05*row["model_over_h"]
    print(f"Maximum independent Volterra residual: {max(r['volterra_residual'] for r in rows):.3e}")
    print(f"Maximum absolute discrete linearization gap: {max(abs(r['gap']) for r in rows):.3e}")
    if args.write:
        with TABLE.open("w",encoding="utf-8",newline="") as out:
            writer = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k:(v if isinstance(v,int) else f"{v:.13e}")
                                 for k,v in row.items()})
        print(f"Wrote {len(rows)} rows.")
    else:
        with TABLE.open(encoding="utf-8",newline="") as src:
            reader = csv.DictReader(src)
            assert reader.fieldnames == list(rows[0])
            data = list(reader)
        assert len(data)==len(rows)
        for a,b in zip(data,rows):
            for k in ("Z","nodes","outer"):
                assert int(a[k])==b[k]
            for k in ("trace","origin","last_value","last_model","constant_over_h",
                      "model_over_h","Z_sup_error","min_one_minus_ru"):
                assert np.isclose(float(a[k]),b[k],rtol=.005,atol=5.e-6), (k,a[k],b[k])
        print(f"Checked {len(rows)} rows against origin.csv.")
    print("PASS. Finite diagnostics on radial grids only.")


if __name__ == "__main__":
    main()
