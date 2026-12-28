#!/usr/bin/env python3
"""Finite checks for Sharp-Ordered-Pairs.tex.
Requires Python 3.10+, NumPy and SciPy. No external files needed.
"""
from __future__ import annotations

import csv
from fractions import Fraction as F
import math
import os
from pathlib import Path

for var in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def powers():
    X_rank = 1 + F(2, 3)
    E = X_rank
    A = 2 - F(1, 2) / 2
    require(X_rank == 2 - F(2, 6) == F(5, 3), "small angular momenta")
    require(F(31, 60) * 5 < 1 + E, "outer exchange tail")
    require(A == 2 - F(3, 2) / 6 == 2 - F(5, 2) / 10, "tails of diagonal")
    require(A == F(5, 3) + F(1, 2) / 6, "top angular intervals")
    layer = (A - E / 2) * F(2, 3)
    cost = E + layer / 2
    require(layer == F(11, 18) and cost == A + E / 2 - layer, "balance")
    require(cost == F(71, 36) and (cost + 1) / 3 == F(107, 108), "final power")


def cap_checks():
    # Mass of {x_1<d} for the radial log-uniform probability in TF coordinates.
    for X in (3, 100, 10**6):
        a = X**-2
        for d in (0., a/3, a, math.sqrt(a), 0.7, 1., 2.):
            b = min(1., max(a, d))
            closed = (math.log(b/a) + 0.5*(math.log(1/b) + d*(1/b - 1)))
            closed /= math.log(1/a)
            f = lambda u: min(1., (1. + d * math.exp(-u))/2.)
            exact, _ = quad(f, math.log(a), 0., points=[math.log(b)], epsabs=1e-12)
            require(abs(exact / math.log(1/a) - closed) < 2e-12, "log-radius cap")


def tf_field():
    """Neutral solution in logarithmic coordinates with its two endpoint limits."""
    a = 0.5 * (3. * np.pi / 4.)**(2./3.)
    lo, hi = -30., 24.

    def ode(s, w):
        b, p = w
        return np.vstack(((3 - p) / 2, p + p*p - 12 * np.exp(b)))

    def bc(left, right):
        return np.array([left[0] - 1.5*lo + np.log(12), right[1] - 3.])

    s = np.linspace(lo, hi, 1025)
    t = np.exp(s)
    frac = t/(144.**(1./3.) + t)
    guess = np.vstack((1.5*np.log(frac), 3*frac))
    sol = solve_bvp(ode, bc, s, guess, tol=3e-10, max_nodes=50000)
    require(sol.success, sol.message)

    def field(s):
        v = s - np.log(a)
        b = sol.sol(v)[0]
        return 2.*np.exp(s + 2.*(b + np.log(12.)) - 3.*v)

    return field


def action(g, peak, alpha, rule):
    """Simple roots followed by a sine substitution on each radial interval."""
    f = lambda s: g(s) - alpha*alpha
    left = brentq(f, -11., peak, xtol=1e-14)
    right = brentq(f, peak, 11., xtol=1e-14)
    x, w = rule
    half = (right-left)/2.
    t = x*np.pi/2.
    s = (left+right)/2. + half*np.sin(t)
    y = f(s)
    require(np.min(y) > -1.e-10, "turning-point interval")
    return half/2. * (w @ (np.cos(t)*np.sqrt(np.maximum(0., y))))


def roots(g, X, modes, resolution, length=10):
    """Dirichlet eigenvalues of -X^-2 d^2/ds^2 - g on a uniform grid."""
    K = X*resolution
    x = np.arange(-length*K + 1, length*K)/K
    diag = 2.*resolution**2 - g(x)
    off = np.full(len(x)-1, -float(resolution**2))
    ans = []
    for n in modes:
        e = eigh_tridiagonal(diag, off, eigvals_only=True, select="i",
                              select_range=(n, n), lapack_driver="stebz",
                              check_finite=False, tol=2.e-13)[0]
        require(e < 0, "bound state")
        ans.append(e)
    return np.asarray(ans)


def verify():
    powers()
    cap_checks()
    print("Exact exponent balances and 21 half-space masses verified.")
    fields = tf_field()
    rule = roots_legendre(256)
    rule2 = roots_legendre(512)
    rule3 = roots_legendre(1024)
    rows = []
    print("X   model        max |phase|    grid change         quadrature change     max curvature")
    for X in [48, 96, 192, 384]:
        for name in ["solvable", "neutral", "C2"]:
            if name == "solvable":
                g = lambda s: 1. / np.cosh(s)**2
            elif name == "neutral":
                g = fields
            else:
                g = lambda s: fields(s)*(1. + (0.3 + np.abs(np.tanh(s-0.15))**2.5)/X)
            peak = minimize_scalar(lambda s: -g(s), method="bounded",
                                   bounds=(-3., 3.), options={"xatol": 1.e-12}).x
            H = float(g(peak))
            targets = (1.05*X**(-1./6.), 0.77*math.sqrt(H),
                       math.sqrt(H-1.2/math.sqrt(X)))
            modes = [int(X*action(g, peak, a, rule2)) for a in targets]
            require(len(set(modes)) == 3, "distinct checks")
            # Cancel the quadratic and quartic mesh errors successively.
            coarse, medium, fine = [roots(g, X, modes, p) for p in (10, 20, 40)]
            c4, f4 = (4.*medium-coarse)/3., (4.*fine-medium)/3.
            vals = (16.*f4-c4)/15.
            results = []
            for n, val, second in zip(modes, vals, f4):
                alpha = math.sqrt(-val)
                d = H + val
                a = action(g, peak, alpha, rule2)
                a0 = action(g, peak, alpha, rule)
                phase = X*a - (n + 0.5)
                grid = X*abs(a - action(g, peak, math.sqrt(-second), rule2))
                quad_delta = X*abs(a-a0)
                exact = None
                if name == "solvable":
                    expected = (math.sqrt(1.+4.*X*X)-1.-2.*n)/(2.*X)
                    exact = abs(alpha - expected)
                    require(exact < 1.e-8 and abs(a-1.+alpha) < 1.e-11,
                            "solvable field")
                require(alpha >= X**(-1./6.) and d >= 1./math.sqrt(X), "good range")
                require(abs(phase) < 0.15 and grid < 2.e-4 and quad_delta < 2.e-5,
                        "phase or refinement warning")
                step = 0.01*min(alpha, math.sqrt(H) - alpha)
                def curvature(dalpha, rule_c):
                    u = [action(g, peak, alpha + j*dalpha, rule_c) for j in (-1, 0, 1)]
                    return (u[0] + u[2] - 2*u[1]) / dalpha**2

                c0 = curvature(step, rule3)
                curv = (4.*curvature(step/2., rule3) - c0)/3.
                c_change = abs(c0 - curvature(step, rule2))
                require((name == "solvable" and abs(curv) < 1.e-6)
                        or (name != "solvable" and curv < 0.), "action curvature")
                require(c_change < 5.e-3, "curvature mesh")
                rows.append([X, name, n, f"{alpha:.12f}", f"{d:.12f}", f"{phase:.10e}",
                             f"{X**(1./3.) * abs(phase):.8e}", f"{grid:.5e}",
                             f"{quad_delta:.5e}", "" if exact is None else f"{exact:.5e}",
                             f"{curv:.7e}", f"{c_change:.5e}"])
                results.append((abs(phase), grid, quad_delta, curv))
            pmax, gmax, qmax, cmax = np.max(results, axis=0)
            print(f"{X:3d} {name:8s}   {pmax:11.5e}    {gmax:11.5e}         {qmax:11.5e}          {cmax:11.5e}",
                  flush=True)
    out = Path(__file__).resolve().parent / "sharp.csv"
    with out.open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["X", "model", "radial_index", "alpha", "depth", "phase_error",
                         "scaled_abs_phase", "phase_grid_change", "phase_quad_change",
                         "analytic_alpha_error", "curvature", "curvature_quad_change"])
        writer.writerows(rows)
    print(f"{len(rows)} phase checks written to sharp.csv. Diagnostics have no directed error bounds.")


if __name__ == "__main__":
    verify()
