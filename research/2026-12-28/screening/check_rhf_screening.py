"""Finite checks for Screening and ordered pairs in a neutral reduced Hartree-Fock atom.

The radial grid and the fully corrective iteration adapt check_hartree.py in
Constrained-Nuclear-Bridge. This version imposes trace exactly Z, allows
positive levels in the finite box, and tests the electronic screening
against an independent Thomas-Fermi boundary-value computation.

Python 3.10+, NumPy and SciPy. No data downloads. Assertions must be enabled.
Floating-point calculations are not interval enclosures.
"""
from __future__ import annotations
import argparse
import csv
from fractions import Fraction as Q
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"


def powers():
    """Check exponent arithmetic and sufficient strict coefficient bounds."""
    kappa = Q(61, 20)
    slope = Q(1, 20)
    u_max = slope + kappa*(kappa+1)
    t_max = u_max / Q(119, 10)
    assert t_max < Q(1043, 1000)
    # (2/3) (0.97)^(-1/3) < 0.68 by cubing.
    assert Q(2, 3)**3 < Q(68, 100)**3 * Q(97, 100)
    c = Q(19, 20)
    beta = Q(21, 100)
    assert Q(68, 100)*t_max - Q(1, 2) < beta
    # Reserve 1/20 of the gradient energy. Check both affine coefficients.
    margin0 = c*(c-c*c) - beta*slope
    margin1 = c*c - beta*(1+kappa)
    assert margin0 > Q(3, 100) and margin1 > 0
    a = (5-kappa)/(7-kappa)
    assert a == Q(39, 79) and 0 < a < Q(1, 2)
    assert 1 - 2*a == Q(1, 79)
    assert 4*a/3 == Q(52, 79) < Q(3, 4)
    assert (a*(7-kappa) + kappa-5) == 0
    assert 3*(2-kappa) < -1
    assert Q(5, 3)-Q(14, 9) == Q(1, 9)
    assert Q(-3, 5) + Q(4, 5)*(-3) == -3
    assert Q(-3, 5) + Q(4, 5)*(-1) < -1
    # Worst exponent at the small-to-large shell crossing.
    assert Q(3, 2)*Q(1, 5) == Q(1, 2)-Q(1, 5) == Q(3, 10)
    assert 2*(4*a/3-1)+3*(1-a)/3 == Q(-14, 79)
    assert 5*a/3 == Q(65, 79) < 1
    assert Q(1, 4)*(kappa-3)/2 == Q(1, 160)
    assert Q(1, 9*160) < Q(1, 237)
    print("Exact coefficient checks")
    print("t upper bound", t_max, "Hardy margins", margin0, margin1)
    print("cutoff exponent in h", a, "outer gain in Z", (1-2*a)/3,
          "shift exponent in Z", 4*a/3)


CHARGES = (17, 18, 53, 54, 117, 118, 248, 500)
GRIDS = ((1200, 20), (2400, 20), (2400, 40))
# Radii are in Bohr, radial spectral energies in Z^2 Hartree.
GAP_TOL = 1.e-11


def tf_solution(left=-32., right=24., tol=3.e-10):
    """Use s=log t, b=log(t^(3/2) sqrt(chi)/12), p=-t chi'/chi."""
    import numpy as np
    from scipy.integrate import solve_bvp

    def ode(_, values):
        b, p = values
        return np.vstack(((3-p)/2, p+p*p-12*np.exp(b)))

    def boundary(v0, v1):
        return np.array([v0[0]-(1.5*left-np.log(12.)), v1[1]-3.])

    x = np.linspace(left, right, 1001)
    t = np.exp(x)
    ratio = t/(144**(1/3)+t)
    guess = np.vstack((1.5*np.log(ratio), 3*ratio))
    sol = solve_bvp(ode, boundary, x, guess, tol=tol, max_nodes=50000)
    assert sol.success, sol.message

    def screening(arg):
        x = np.log(arg)
        assert x.min() > left and x.max() < right
        b, p = sol.sol(x)
        log_chi = 2*(b+np.log(12.))-3*x
        result = -np.expm1(log_chi)
        assert np.all((result > 0) & (result <= 1))
        return result
    return screening


def solve(z, nodes, box):
    """Minimize the convex finite-dimensional model at trace exactly z.

    The linear minimization is a radial tridiagonal spectral problem. Each
    column of the convex hull stores a radial mass vector and an energy
    before adding electron-electron repulsion. The Frank-Wolfe gap is
    recomputed in the final self-consistent potential.
    """
    import numpy as np
    from scipy.linalg import eigh_tridiagonal

    x = np.linspace(0., 1., nodes+2)
    # u=Z r. Dirichlet boundary at u=0 and u=Z box.
    mesh = np.expm1(np.log1p(box*z)*x)
    u, du = mesh[1:-1], np.diff(mesh)
    weights = (du[:-1]+du[1:])/2
    kinetic = (1/du[:-1]+1/du[1:])/(2*weights)
    off = -0.5/(du[1:-1]*np.sqrt(weights[1:]*weights[:-1]))

    def field(mass):
        right = np.cumsum((mass/u)[::-1])[::-1]
        return (np.cumsum(mass)/u+right-mass/u)/z

    def minimize(v):
        end = 0.
        for _ in range(15):
            # No omitted angular momentum can have an eigenvalue <= end.
            barrier = max(0., float(np.max(2*u*(1+u*(end-v)))))
            stop = int(np.sqrt(barrier))+1
            assert stop*(stop+1) > barrier
            levels = []
            for ell in range(stop):
                diag = kinetic+v-1/u+(ell*(ell+1)/2)/u**2
                ev, vec = eigh_tridiagonal(
                    diag, off, select="v", select_range=(-2., end),
                    lapack_driver="stebz", tol=2.e-14, check_finite=False,
                )
                if ell == 0:
                    first = eigh_tridiagonal(
                        diag, off, select="i", select_range=(0, 0),
                        eigvals_only=True, lapack_driver="stebz",
                        tol=1.e-12, check_finite=False,
                    )[0]
                    assert first > -2.
                for i, level in enumerate(ev):
                    levels.append((level, ell, i, vec[:, i]**2))
            q = np.zeros_like(u)
            remaining = z
            emission = 0.
            for level, ell, i, prob in sorted(levels, key=lambda a: a[:3]):
                count = min(remaining, 2*(2*ell+1))
                q += count*prob
                emission += count*level
                remaining -= count
                if remaining == 0:
                    assert abs(q.sum()-z) < 1.e-9
                    return emission-v @ q, q, -level
            end = max(6./(box*z)**2, 4*end)
        raise RuntimeError("Could not locate the top occupied level")

    init = (1-(1+u/(2*z**(2/3)))**(-3))/u
    energy, p, mu = minimize(init)
    masses = p[None, :].copy()
    energies = np.array([energy])
    mix = np.ones(1)
    for step in range(1, 151):
        v = field(p)
        energy_q, q, mu = minimize(v)
        gap = float(energy-energy_q+v @ (p-q))
        if gap <= GAP_TOL:
            assert gap > -2.e-10 and abs(p.sum()-z) < 1.e-8
            return u/z, p, v*z**2, mu*z**2, gap*z**2, step+1
        masses = np.vstack((masses, q))
        energies = np.append(energies, energy_q)
        mix = np.append(mix, 0.)
        # Optimize on the affine span, dropping vertices as their
        # coefficient reaches zero. The final gap tests the whole grid.
        for _ in range(len(mix)):
            if len(mix) == 1:
                break
            basis = masses[1:]-masses[0]
            potentials = np.array([field(row) for row in basis])
            hessian = basis @ potentials.T
            gradient = energies[1:]-energies[0]+basis @ field(masses[0])
            y = np.linalg.lstsq(hessian, -gradient, rcond=1.e-13)[0]
            candidate = np.r_[1-y.sum(), y]
            if candidate.min() >= 0:
                mix = candidate
                break
            delta = candidate-mix
            down = delta < 0.
            lam = min(1., np.min(-mix[down]/delta[down]))
            mix += lam*delta
            keep = mix > 1.e-12
            mix = mix[keep]
            mix /= mix.sum()
            masses, energies = masses[keep], energies[keep]
        energy = mix @ energies
        p = mix @ masses
    raise RuntimeError(f"Grid gap not reached for Z={z} on {nodes} nodes")


def row(z, nodes, box, screening, reference):
    import numpy as np

    r, p, electronic, mu, gap, steps = solve(z, nodes, box)
    h = z**(-1/3)
    arg = r/(0.5*(3*np.pi/4)**(2/3)*h)
    tf = (z/r)*screening(arg)
    k = np.minimum(np.minimum(z, np.sqrt(z/r)), r**(-2))
    norm = z**(1/3)*k
    tf_check = np.max(np.abs(tf-(z/r)*reference(arg))/norm)
    assert tf_check < 1.e-4
    ratios = np.abs(electronic-tf)/norm
    core = r <= 1/z
    bulk = (r >= h/2) & (r <= 2*h)
    # Strict exterior count on every mesh sphere.
    exterior = np.cumsum(p[::-1])[::-1]-p
    atom = z/r-electronic
    assert np.all(atom >= -2.e-9)
    assert np.all(atom <= exterior/r+2.e-9)
    # Check Newton's formula at a small set of nodes independently.
    chosen = np.linspace(0, r.size-1, 21).astype(int)
    direct = 1./np.maximum(r[chosen, None], r[None, :]) @ p
    residual = float(np.max(abs(direct-electronic[chosen])))
    assert residual < 1.e-8
    return dict(Z=z, nodes=nodes, box=box, linear_solves=steps,
                trace=float(p.sum()), gap_Ha=gap, mu_Ha=mu,
                max_ratio=float(max(ratios)),
                core_ratio=float(max(ratios[core])),
                bulk_ratio=float(max(ratios[bulk])),
                max_count_weight=float(max(exterior*np.minimum(r, r**3))),
                tf_difference=float(tf_check), newton_residual=residual)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that checks are enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", type=Path, help="write the finite grid table")
    parser.add_argument("--exact", action="store_true",
                        help="only check powers and constants, standard library")
    args = parser.parse_args()
    powers()
    if args.exact:
        return
    import numpy as np
    import scipy
    print("NumPy", np.__version__, "SciPy", scipy.__version__)
    screening = tf_solution()
    reference = tf_solution(-38., 30., 1.e-10)
    print("Fixed trace in a Dirichlet box. Numerical shifts may be negative.")
    print("Z    max ratio    bulk ratio   delta grid    delta box     shift (20)   shift (40)")
    rows = []
    for z in CHARGES:
        item = [row(z, n, b, screening, reference) for n, b in GRIDS]
        rows += item
        a, b, c = item
        dx = abs(a["max_ratio"]-b["max_ratio"])
        dr = abs(b["max_ratio"]-c["max_ratio"])
        print(f"{z:3d}  {b['max_ratio']:11.6g}  {b['bulk_ratio']:11.6g}"
              f"  {dx:11.4e}  {dr:11.4e}  {b['mu_Ha']:11.5g}  {c['mu_Ha']:11.5g}")
    print("max absolute errors over", len(rows), "grids")
    print("trace", f"{max(abs(r['trace']-r['Z']) for r in rows):.4e}")
    for key in ("gap_Ha", "tf_difference", "newton_residual"):
        print(key, f"{max(abs(r[key]) for r in rows):.4e}")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as fp:
            writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for r in rows:
                writer.writerow({k: v if isinstance(v, int) else f"{v:.12e}"
                                 for k, v in r.items()})
    print("PASS. Discrete diagnostics only. No continuum asymptotic is fitted.")


if __name__ == "__main__":
    main()
