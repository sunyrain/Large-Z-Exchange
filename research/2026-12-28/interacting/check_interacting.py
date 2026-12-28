"""Finite identities for Interacting-Atomic-Density.tex, Python >=3.10.

Run "python check_interacting.py" in a writable folder with NumPy and
SciPy installed. Files interacting.csv and interacting.log are replaced
in that folder.  No network, external input, or random data are used.
"""

from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares


def verify(condition: bool, description: str) -> None:
    if not condition:
        raise ArithmeticError(description)


def exponents() -> int:
    """At the corners of the relevant power ranges, omit logarithms."""
    assert_exact = [
        F(7, 2) / 4 - 1 == -F(1, 8),          # first stopping scale
        (F(9, 4) + F(21, 4)) / 2 == F(15, 4),
        F(35, 9) < 4,                         # second IMS cost
        F(2) * F(4, 9) - 1 == -F(1, 9),       # exterior ell e_*
        F(7, 8) * F(4, 9) - F(1, 2) == -F(1, 9),
        F(1, 2) * F(5, 4) + 2 - 3 == -F(3, 8),
        F(5, 4) * F(4, 9) + F(4, 9) == 1,
        3 * F(4, 9) - F(7, 9) == F(5, 4) * F(4, 9),
    ]
    verify(all(assert_exact), "outer exponents")
    tests = len(assert_exact)
    for sig in (F(1, 4), F(1, 64), F(1, 1024)):
        for i in range(-720, 161):
            t = F(i, 360)                      # lambda = X^t
            if t <= F(1, 4):
                w = t/2 if t <= 0 else -4*t
                eta = -sig + (t/2 if t <= 0 else 5*t)
                mass = min(max(F(0), eta/2), -sig/2 + (-t if t <= 0 else 6*t))
                cost = w + max(mass, mass/2, eta/2)
                verify(cost < -sig/100, "second pass")
                tests += 1
            kap = sig/100
            hl = -1 + (-t/2 if t <= 0 else t)
            w = min(F(0), -3*t)
            a0 = max(F(0), F(5, 4)*t)
            ee = -kap + (t if t <= 0 else 4*t)
            mm = max(a0, hl + ee - a0)
            mr = min(t/4, -sig/2-t) if t <= 0 else min(mm, -sig/2+6*t)
            bb = max(a0+mr, hl+ee)
            verify(w+bb < 0, "quadratic bound")
            verify(w+a0+bb/2 < 0, "initial linear term")
            verify(w+(ee+max(mm, a0))/2 < 0, "other linear terms")
            tests += 3
    return tests


@dataclass
class State:
    vector: np.ndarray
    columns: np.ndarray
    matrix: np.ndarray
    density: np.ndarray
    kinetic: float
    repulsion: float
    gap: float


class Cluster:
    """Five positions, two spin states, no restriction on total spin."""

    def __init__(self, n: int):
        self.n = n
        self.x = np.array([.40, 1.14, 1.90, 2.70, 3.61])
        d = len(self.x)
        self.d = d
        self.eye = np.eye(2*d)
        self.kernel = ((self.x[:, None]-self.x[None, :])**2 + .75**2)**(-.5)
        self.nucleus = -n / np.sqrt(self.x**2 + .70**2)
        self.spatial_t = (np.eye(d) - .5*np.eye(d, k=1) - .5*np.eye(d, k=-1))
        self.t = np.kron(self.spatial_t, np.eye(2))
        self.kernel_spin = np.repeat(np.repeat(self.kernel, 2, axis=0), 2, axis=1)
        basis = list(combinations(range(2*d), n))
        lower = {c: j for j, c in enumerate(combinations(range(2*d), n-1))}
        dim = len(basis)
        self.a = np.zeros((2*d, len(lower), dim))
        self.m = np.zeros((dim, d))
        for col, occ in enumerate(basis):
            for j, p in enumerate(occ):
                self.a[p, lower[occ[:j] + occ[j+1:]], col] = (-1)**j
                self.m[col, p//2] += 1
        self.pair = .5 * (np.sum((self.m @ self.kernel)*self.m, axis=1)
                          - self.m @ np.diag(self.kernel))
        self.t_many = np.zeros((dim, dim))
        for i, j in zip(*np.nonzero(self.t)):
            self.t_many += self.t[i, j] * (self.a[i].T @ self.a[j])
        self.identity_indices = np.diag_indices(dim)
        self.a_flat = self.a.reshape(2*d*len(lower), dim)

    def make_state(self, v: float, potential: np.ndarray) -> State:
        h = self.t_many.copy()
        h[self.identity_indices] += self.m @ potential + v*self.pair
        vals, vecs = eigh(h, subset_by_index=[0, 1], driver="evr",
                          overwrite_a=True, check_finite=False)
        y = vecs[:, 0]
        columns = (self.a_flat @ y).reshape(2*self.d, -1)
        g = columns @ columns.T
        n = y**2 @ self.m
        verify(abs(np.trace(g) - self.n) < 1e-10, "number")
        verify(np.max(np.abs(np.diag(g).reshape(-1, 2).sum(axis=1) - n))
               < 1e-11, "density")
        verify(vals[1]-vals[0] > 1e-6, "ground-state gap")
        return State(y, columns, g, n, float(np.trace(self.t @ g)),
                     float(y**2 @ self.pair), float(vals[1]-vals[0]))

    def rhf(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        # With a gap, filling the self-consistent operator certifies the
        # minimum of the convex direct functional at exact fixed trace.
        def fill(n):
            val, vec = eigh(self.spatial_t +
                            np.diag(self.nucleus + self.kernel @ n))
            occ = vec[:, :self.n//2]
            return 2*np.sum(occ**2, axis=1), val, occ

        fit = least_squares(lambda y: fill(y)[0]-y, np.full(self.d, self.n/self.d),
                            xtol=1e-13, gtol=1e-13, ftol=1e-13, max_nfev=400)
        verify(np.max(np.abs(fit.fun)) < 1e-10, "rHF field")
        n, vals, occ = fill(fit.x)
        p = np.kron(occ @ occ.T, np.eye(2))
        shift = (vals[self.n//2-1] + vals[self.n//2])/2
        k = self.t + np.diag(np.repeat(self.nucleus+self.kernel @ n-shift, 2))
        verify(np.max(np.abs(p @ k - k @ p)) < 1e-10, "filling")
        gap = vals[self.n//2] - vals[self.n//2-1]
        verify(gap > 1e-6, "rHF gap")
        return p, n, k, gap

    def interpolate(self, v: float, density: np.ndarray) -> State:
        # A ground state at any one-site multiplier matching the requested
        # density minimizes T+vW at that density. Fix the last-site gauge.
        def solve(y):
            return self.make_state(v, self.nucleus + np.append(y, 0.))

        fit = least_squares(lambda y: (solve(y).density-density)[:-1],
                            (1-v) * (self.kernel @ density)[:-1],
                            xtol=1e-13, gtol=1e-13, ftol=1e-13, max_nfev=400)
        state = solve(fit.x)
        verify(np.max(np.abs(state.density-density)) < 2e-9, "constrained density")
        return state

    def observable(self, op: np.ndarray, state: State) -> np.ndarray:
        return self.a_flat.T @ (op @ state.columns).ravel()

    def direct(self, n):
        return .5 * float(n @ self.kernel @ n)

    def fock(self, g):
        return .5 * float(np.sum(g*g*self.kernel_spin))

    def energy(self, g, n):
        return float(np.trace(self.t @ g) + self.nucleus @ n + self.direct(n))


    def variance(self, s: State, q: np.ndarray, f: np.ndarray) -> tuple[float, ...]:
        ident = self.eye
        fmat = np.diag(np.repeat(f, 2))
        g = s.matrix
        a = q @ fmat @ q
        c = (ident-q) @ fmat @ (ident-q)
        b = (ident-q) @ fmat @ q
        mu = f @ s.density
        m = self.observable(fmat, s) - mu*s.vector
        aa = self.observable(b.T, s)
        bb = self.observable(a+c, s) - mu*s.vector
        v0 = np.trace(g @ fmat @ (ident-g) @ fmat)
        left = v0 - m @ m
        sq = np.trace((g-q) @ fmat @ (g-q) @ fmat)
        right = (np.trace((ident-g) @ a @ a) + np.trace(g @ c @ c) - sq
                 + aa @ aa - 2*aa @ m - (aa+bb) @ (aa+bb))
        count = self.m @ f
        pair = s.vector**2 @ (count**2 - self.m @ (f*f))
        pair_difference = mu**2 - np.trace(g @ fmat @ g @ fmat) - pair
        bound1 = np.trace(fmat @ q) * np.trace(fmat @ (ident-q) @ g @ (ident-q))
        bound2 = np.trace(fmat @ (ident-q)) * np.trace(fmat @ q @ (ident-g) @ q)
        verify(aa @ aa <= min(bound1, bound2) + 1e-11, "two endpoints")
        return (abs(left-right), abs(left-pair_difference),
                np.linalg.norm(q @ g-g @ q), np.linalg.norm(aa))


def cases() -> tuple[list[dict[str, object]], list[float]]:
    rows = []
    errors = np.zeros(4)
    for n in (2, 4, 6):
        c = Cluster(n)
        p, n0, k, pgap = c.rhf()
        ph = c.make_state(1., c.nucleus)
        e0 = c.energy(p, n0)
        fock0 = c.fock(p)
        previous = None
        for v in (0., .5, 1.):
            state = c.interpolate(v, ph.density) if v < 1. else ph
            g, rho = state.matrix, state.density
            direct = c.direct(rho)
            exchange = c.fock(g)
            corr = direct-exchange-state.repulsion
            rel = c.energy(g, rho) - e0
            e_spec = np.trace(k @ (g-p))
            dist = c.direct(rho-n0)
            sf = p @ (c.eye-g) @ p + (c.eye-p) @ g @ (c.eye-p)
            tr_abs = np.trace(((c.eye-2*p) @ k) @ sf)
            errors[0] = max(errors[0], abs(rel-e_spec-dist), abs(tr_abs-e_spec))
            errors[1] = max(errors[1], np.max(np.abs(rho-ph.density)))
            values = []
            for f in (np.array([1., 1., 0., 0., 0.]),
                      np.array([.2, .5, .7, .4, .1]),
                      np.array([1., 0., .25, 0., .75])):
                values.append(c.variance(state, p, f))
            x, y, comm, a_norm = np.max(values, axis=0)
            errors[2] = max(errors[2], x)
            errors[3] = max(errors[3], y)
            verify(rel >= -1e-10 and e_spec >= -1e-10 and dist >= -1e-10, "energy")
            verify(corr >= -1e-10, "comparison at fixed one-body matrix")
            if v == 0.:
                verify(abs(corr) < 1e-10, "determinant at zero coupling")
            if previous is not None:
                verify(state.kinetic >= previous.kinetic - 1e-9
                       and state.repulsion <= previous.repulsion + 1e-9, "monotonicity")
            if v == 1.:
                verify(rel <= corr + exchange - fock0 + 1e-10, "physical comparison")
            previous = state
            row = dict(electrons=n, dimension=len(state.vector), coupling=v,
                       kinetic=state.kinetic, repulsion=state.repulsion,
                       relative_energy=rel, spectral_energy=e_spec, half_coulomb=dist,
                       covariance=corr, fock=exchange, rhf_fock=fock0,
                       commutator=comm, annihilation_fluctuation=a_norm,
                       state_gap=state.gap, rhf_gap=pgap)
            rows.append(row)
    verify(max(errors) < 2e-9, "finite checks")
    return rows, list(errors)


def main() -> None:
    nt = exponents()
    rows, err = cases()
    with Path("interacting.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(rows[0].keys())
        for row in rows:
            vals = []
            for val in row.values():
                if isinstance(val, (int, str)):
                    vals.append(val)
                else:
                    vals.append(f"{0. if abs(val) < 1e-10 else val:.9f}")
            writer.writerow(vals)
    msg = [
        "Finite checks for Interacting-Atomic-Density.tex",
        f"Rational exponent checks passed  {nt}",
        f"Constrained ground states  {len(rows)}",
        f"Independent count tests  {3 * len(rows)}",
        f"Maximum relative and spectral identity error  {err[0]:.4e}",
        f"Maximum site-density discrepancy  {err[1]:.4e}",
        f"Maximum variance-identity error  {err[2]:.4e}",
        f"Maximum pair-count identity error  {err[3]:.4e}",
        "Occupation, spectral filling, energy comparisons and monotonicity passed.",
        "Finite softened clusters only. No continuum or asymptotic coefficient is fitted.",
    ]
    Path("interacting.log").write_text("\n".join(msg)+"\n", encoding="utf-8")
    print("\n".join(msg))


if __name__ == "__main__":
    main()
