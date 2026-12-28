"""Independent checks for Correlation-in-Neutral-Atoms.tex.

Python 3.10 or later and NumPy. Run in a writable directory. This script
replaces correlation.csv and correlation.log in that directory. It reads
no data files and makes no network connections.
"""

from __future__ import annotations

import csv
import math
import os
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from numpy.linalg import norm


def check(condition: bool, name: str) -> None:
    if not condition:
        raise ArithmeticError(name)


def adj(matrix: np.ndarray) -> np.ndarray:
    return matrix.conj().T


class NumberSector:
    """Fermions over d complex modes. The columns of psi purify a mixture."""

    def __init__(self, d: int, number: int, copies: int, rng):
        self.d = d
        sector = list(combinations(range(d), number))
        below = {cfg: i for i, cfg in enumerate(combinations(range(d), number-1))}
        a = np.zeros((d, len(below), len(sector)), dtype=complex)
        for j, cfg in enumerate(sector):
            for k, i in enumerate(cfg):
                a[i, below[cfg[:k]+cfg[k+1:]], j] = (-1)**k
        self.a = a.reshape(-1, len(sector))
        p = (rng.normal(size=(len(sector), copies))
             + 1j*rng.normal(size=(len(sector), copies)))
        self.psi = p/norm(p)
        self.ann = (self.a @ self.psi).reshape(d, -1)
        self.g = self.ann @ adj(self.ann)
        check(abs(np.trace(self.g)-number) < 1e-11, "occupation sum")

    def apply(self, mat, psi=None):
        ann = self.ann if psi is None else (self.a @ psi).reshape(self.d, -1)
        return adj(self.a) @ (mat @ ann).reshape(self.a.shape[0], -1)

    def expect(self, mat):
        return np.trace(self.g @ mat)


def trial(d: int, number: int, copies: int, scale: float, rng) -> dict[str, float]:
    s = NumberSector(d, number, copies, rng)
    eye = np.eye(d)
    side = (d-2)//2
    p = np.diag(np.arange(d) < side).astype(float)
    j = np.diag(np.arange(d) >= d-side).astype(float)
    m = eye-p-j
    # A positive count in an energy basis that does not diagonalize it.
    ar = rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))
    unitary, _ = np.linalg.qr(ar)
    values = np.linspace(.00, 1., d)**1.5
    f = scale*(unitary*values) @ adj(unitary)
    g = s.g
    psi = s.psi
    mu = s.expect(f).real
    total = s.apply(f)
    centred = total-mu*psi
    v0 = np.trace(g @ f @ (eye-g) @ f).real
    delta = v0 - norm(centred)**2
    pp, uu, jj = p @ f @ p, m @ f @ m, j @ f @ j
    b, d1, f1 = m @ f @ p, j @ f @ p, j @ f @ m
    c = b+d1+f1
    diag = pp+uu+jj
    direct = s.apply(c)
    rev = s.apply(adj(c))
    r2 = norm(rev)**2
    normal = (v0 - 2*s.expect(f @ c-c @ f).real
              + s.expect(adj(c) @ c-c @ adj(c)).real)
    core = (np.trace((eye-g) @ pp @ pp)
            + s.expect(uu @ uu+jj @ jj+2*f1 @ adj(f1))
            + 2*s.expect(f1 @ b).real + 4*s.expect(f1 @ uu).real
            - np.trace((g-p) @ f @ (g-p) @ f))
    lhs1 = delta + norm(centred-direct+rev)**2
    rhs1 = normal + 2*r2 - 2*np.vdot(rev, direct).real
    rhs2 = (normal+r2 - 2*np.vdot(rev, centred).real
            - norm(rev+s.apply(diag)-mu*psi)**2)

    # P and J have matching labelled bands, M has the two central modes.
    pi = [np.diag(np.arange(d) == i).astype(float) for i in range(side)]
    ji = [np.diag(np.arange(d) == d-1-i).astype(float) for i in range(side)]
    ci = []
    ps, js = np.zeros_like(eye), np.zeros_like(eye)
    for y, z in zip(pi, ji):
        ps = ps+y
        u = (m+js) @ f @ y
        v = z @ f @ (m+ps)
        ci.append(u+v)
        # For each reverse transition, use the depleted end.
        hole = np.trace(f @ y @ (eye-g) @ y).real
        particle = np.trace(f @ z @ g @ z).real
        check(norm(s.apply(adj(u)))**2 <= np.trace(f @ (m+js)).real*hole + 1e-12,
              "hole endpoint")
        check(norm(s.apply(adj(v)))**2 <= np.trace(f @ (m+ps)).real*particle + 1e-12,
              "particle endpoint")
        js = js+z
    check(norm(sum(ci)-c) < 2e-12, "transition partition")
    ordered = np.zeros_like(psi)
    comm = np.zeros_like(psi)
    cost = 0.
    br = np.zeros_like(c)
    for i, transition in enumerate(ci):
        partial = 2*br+transition
        ordered += s.apply(transition, s.apply(partial))
        cost += norm(s.apply(adj(transition)))*norm(s.apply(partial))
        for k in range(i):
            pair = ci[k] @ transition-transition @ ci[k]
            middle = ji[k] @ f @ m @ f @ pi[i] - ji[i] @ f @ m @ f @ pi[k]
            check(norm(pair - middle) < 2e-12, "intermediate block")
            comm += s.apply(pair)
            cost += abs(s.expect(pair))
        br += transition
    square = s.apply(c, direct)
    check(abs(np.vdot(psi, square)) <= cost + 1e-11, "ordered Cauchy-Schwarz")
    residuals = [abs(normal-core), abs(lhs1-rhs1), abs(delta-rhs2),
                 norm(square-ordered-comm),
                 abs(np.vdot(psi, square)-np.vdot(rev, direct))]
    check(max(residuals) < 2e-11, "finite variance and transition identities")
    return dict(max_error=max(residuals), core_error=residuals[0],
                variance_error=max(residuals[1:3]), order_error=residuals[3],
                comm_norm=norm(comm), comm_expect=abs(np.vdot(psi, comm).real),
                coherence=abs(s.expect(f1 @ b)), reverse=math.sqrt(r2),
                matrix_commutator=norm(p @ g-g @ p), difference=delta)


def scale_cost(k: int) -> tuple[float, float, float, float]:
    """Compare the two weights in the integral at the larger label."""
    ell = 2.**(-k)
    top = .25
    labels = 2.**np.arange(0, k+1)*ell
    vals = []
    for s in labels:
        split = min(top, ell/s)
        integral = 2*(math.sqrt(split)-math.sqrt(ell))
        integral += 2*(ell/s)*(split**(-.5) - top**(-.5))
        vals.append(math.sqrt(s/ell)*integral)
    weights = np.array(vals)
    ordered = norm(weights)
    uncut = norm(weights/np.sqrt(labels))
    check(np.max(weights) < 4., "uniform labelled weight")
    check(ordered < 4*math.sqrt(k+1), "sum of ordered weights")
    check(uncut >= weights[0]/math.sqrt(ell), "uncut lower bound")
    return (np.max(weights), ordered, ordered/math.sqrt(k+1), uncut)


def powers() -> int:
    target = (
        (-1+F(5, 4)+F(1, 2) == F(3, 4)),      # inner fourth term
        (-1-F(5, 2)+2 == -F(3, 2)),            # outer fourth term
        (F(3, 4)-F(1, 8) == F(5, 8)),
        (-F(3, 2)+F(5, 8) == -F(7, 8)),
        (-3+2*F(5, 4) == -F(1, 2)),            # middle exchange
        (-3+F(5, 4)+F(1, 2) == -F(5, 4)),
        (-3+4-F(5, 4) == -F(1, 4)),
        (2-F(5, 4)+F(1, 2) == F(5, 4)),
        (-2+F(5, 4)*F(4, 9) == -F(13, 9)),
        (F(3, 2)-F(1, 4) == F(5, 4)),
        (F(3, 2)*F(4, 9)-1 == -F(1, 3)),
    )
    check(all(target), "scaling exponents")
    return len(target)


def main() -> None:
    rng = np.random.default_rng(321047)
    results = []
    for d, n in ((8, 2), (8, 4), (10, 3), (10, 5)):
        for copies in (1, 3):
            for scale in (.03, .5, 1.):
                results.append(trial(d, n, copies, scale, rng))
    check(all(r["comm_norm"] > 1e-10 for r in results), "nonzero commutators")
    check(max(r["comm_expect"] for r in results) > .001, "nontrivial expectation")
    check(max(r["coherence"] for r in results) > .001, "nontrivial coherence")
    rows = [(k, *scale_cost(k)) for k in (5, 9, 13, 17, 21, 25, 29)]
    with Path("correlation.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["k", "largest_ordered_weight", "ordered_norm",
                         "ordered_norm_per_sqrt_k_plus_one", "unrestricted_norm"])
        for k, *values in rows:
            writer.writerow([k]+[f"{v:.10f}" for v in values])

    def maximum(key: str) -> str:
        return f"{max(r[key] for r in results):.6e}"

    lines = [
        "Checks for Correlation-in-Neutral-Atoms.tex",
        f"Fermionic sectors and count tests  {len(results)}",
        f"Maximum discrepancy in all identities  {maximum('max_error')}",
        f"Maximum filled-core identity discrepancy  {maximum('core_error')}",
        f"Maximum variance discrepancy  {maximum('variance_error')}",
        f"Maximum ordering discrepancy  {maximum('order_error')}",
        f"Largest norm of the omitted vector without reordering commutators  {maximum('comm_norm')}",
        f"Largest absolute real expectation of these commutators  {maximum('comm_expect')}",
        f"Largest absolute coherence through the middle space  {maximum('coherence')}",
        f"Largest commutator of the matrix and the filled projection  {maximum('matrix_commutator')}",
        f"Rational scaling checks  {powers()}",
        f"Dyadic time-integral tests  {len(rows)}",
        "The finite tests do not measure an atomic asymptotic coefficient.",
    ]
    Path("correlation.log").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
