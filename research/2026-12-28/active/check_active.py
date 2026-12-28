"""Finite checks for Active-Rank-and-Ordered-Pairs.tex.

Python 3.10+ and NumPy. No arguments or input data. The script replaces
active.csv and active.log in the current directory. It does not access
the network, and it does not estimate a continuum exchange coefficient.
"""

from __future__ import annotations

import csv
import math
import os
from itertools import combinations
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from numpy.linalg import norm


def check(truth, message):
    if not truth:
        raise ArithmeticError(message)


def adj(a):
    return a.conj().T


def random_unitary(d, rng):
    return np.linalg.qr(rng.normal(size=(d, d)) +
                        1j * rng.normal(size=(d, d)))[0]


class Sector:
    """Fixed particle number, full modes first and empty modes last.

    The input vector is supported only on determinants with the chosen
    frozen occupations. All count operators act on the *entire* sector.
    Columns purify a statistical mixture. No projection is applied to
    the intermediate state when the second count is evaluated.
    """

    def __init__(self, d, number, frozen, copies, rng):
        self.d = d
        basis = list(combinations(range(d), number))
        below = {cfg: i for i, cfg in enumerate(combinations(range(d), number-1))}
        self.dim_below = len(below)
        psi = (rng.normal(size=(len(basis), copies)) +
               1j * rng.normal(size=(len(basis), copies)))
        irow, icol, sign = [], [], []
        for j, cfg in enumerate(basis):
            if cfg[frozen-1] != frozen-1 or cfg[-1] >= d-frozen:
                psi[j] = 0.
            for pos, mode in enumerate(cfg):
                irow.append(mode*len(below) + below[cfg[:pos]+cfg[pos+1:]])
                icol.append(j)
                sign.append((-1)**pos)
        self.rows = np.array(irow)
        self.cols = np.array(icol)
        self.sign = np.array(sign)[:, None]
        self.psi = psi/norm(psi)
        self.ann = self.annihilate(self.psi)
        self.g = self.ann @ adj(self.ann)
        self.hole = np.eye(d)-self.g
        self.active = np.diag([float(frozen <= i < d-frozen) for i in range(d)])
        spec = np.linalg.eigvalsh(self.g)
        check(abs(np.trace(self.g)-number) < 2.e-12, "occupation number")
        check((spec[frozen:-frozen] > 1.e-9).all() and
              (spec[frozen:-frozen] < 1.-1.e-9).all(), "fractional modes")
        check(norm(spec[:frozen])+norm(spec[-frozen:]-1.) < 2.e-12,
              "frozen modes")

    def annihilate(self, psi):
        lower = np.zeros((self.d*self.dim_below, psi.shape[1]), dtype=complex)
        lower[self.rows] = self.sign*psi[self.cols]
        return lower.reshape(self.d, -1)

    def count(self, b, psi=None):
        ann = self.ann if psi is None else self.annihilate(psi)
        interm = (b @ ann).reshape(self.d*self.dim_below, -1)
        result = np.zeros_like(self.psi)
        np.add.at(result, self.cols, self.sign*interm[self.rows])
        return result

    def mean(self, b):
        return np.trace(self.g @ b)

    def centered(self, b):
        return self.count(b)-self.mean(b)*self.psi

    def wick(self, b, c):
        return np.trace(self.g @ b @ self.hole @ c)

    def covariance(self, b, c):
        return np.vdot(self.centered(adj(b)), self.centered(c))

    def connected(self, b, c):
        return self.covariance(b, c)-self.wick(b, c)


def trial(d, n, frozen, copies, scale, rng):
    state = Sector(d, n, frozen, copies, rng)
    eye = np.eye(d)
    # Energy and count bases both differ from the natural basis.
    energy = random_unitary(d, rng)
    mode = random_unitary(d, rng)
    value = scale*np.linspace(0., .65, d)**1.5
    f = (mode*value) @ adj(mode)
    g = state.g
    a = state.active
    projectors = [np.outer(col, col.conj()) for col in energy.T]
    side = (d-2)//2
    p = sum(projectors[:side])
    m = sum(projectors[side:side+2])
    j = eye-p-m
    c = m @ f @ p+j @ f @ p+j @ f @ m
    ci = []
    ps, js = np.zeros_like(p), np.zeros_like(p)
    for i in range(side):
        pi, ji = projectors[i], projectors[d-1-i]
        ps += pi
        ci.append((m+js) @ f @ pi + ji @ f @ (m+ps))
        js += ji
    residuals = [norm(sum(ci)-c)]
    lam = state.connected
    ordered, direct = 0j, 0j
    max_raw = 0.
    bound, rsum, previous = 0., 0., np.zeros_like(p)
    for first in ci:
        partner = 2*previous + first
        compressed = a @ partner @ a
        flipped = adj(first)
        lam_pair = lam(first, partner)
        raw = state.covariance(first, partner)
        cut = state.covariance(first, compressed)
        max_raw = max(max_raw, abs(raw-cut))
        residuals.extend([abs(lam_pair-lam(partner, first)),
                          abs(lam_pair-lam(first, compressed)),
                          abs(lam_pair-lam(a @ first @ a, compressed))])
        # Centered adjoint variance contracts under natural compression.
        check(norm(state.centered(adj(compressed))) <=
              norm(state.centered(adj(partner)))+1.e-12, "compressed variance")
        ri = norm(state.count(flipped))
        wi = math.sqrt(max(0., state.wick(first, flipped).real))
        rsum += ri
        cost = (ri+wi)*norm(compressed) + 2*ri*rsum
        check(abs(lam_pair) <= cost + 1.e-12, "connected partner cost")
        bound += cost
        ordered += lam(first, compressed)
        direct += lam_pair
        previous += first
    square = np.vdot(state.psi, state.count(c, state.count(c)))
    reconstructed = state.mean(c)**2 + state.wick(c, c)+ordered
    diff = g-p
    contracted = state.mean(c @ c)-np.trace(diff @ c @ diff @ c)
    residuals.extend([abs(square-reconstructed), abs(ordered-lam(c, c)),
                      abs(direct-lam(c, c)), abs(contracted-state.wick(c, c))])
    check(abs(ordered) <= bound+1.e-12, "ordered connected bound")
    # Real polarization with a commuting multiplier.
    y = (mode*np.cos(np.arange(d)*.71)) @ adj(mode)
    fy = f @ y
    plus, minus = f+.5*fy, f-.5*fy
    pol = abs(2*lam(f, fy)-lam(plus, plus)+lam(minus, minus))
    residuals.append(pol)
    check(max(residuals) < 1.e-11, "finite count identities")
    return {"residual": max(residuals), "square": abs(square-reconstructed),
            "premature": max_raw, "noncommute": norm(a @ p-p @ a),
            "connected": abs(ordered), "polarization": pol}


def past(k):
    return (k-1)*k*(2*k-1)//3


def check_ranks():
    """Check the angular relaxation by integer arithmetic on all subsets."""
    count = tight = 0
    for r in range(17):
        for occupied in combinations(range(16), r):
            cost = 2*sum(i*i for i in occupied)
            rank = sum(4*i+2 for i in occupied)
            k = 1
            while past(k+1) <= cost:
                k += 1
            gap = (2*k*k-rank)*k*k+(2*k+1)*(cost-past(k))
            check(gap >= 0, "angular relaxation")
            tight += int(gap == 0)
            count += 1
    check(count == 2**16, "subset count")
    for k in range(1, 257):
        check(2*sum(i*i for i in range(k)) == past(k), "closed shells")
        check(sum(4*i+2 for i in range(k)) == 2*k*k, "open shell rank")
    return count, tight


def label_norms(k):
    """Time-integrated weight on s_i >= ell with delta=1/8, T0=1/4."""
    ell, delta, upper = 2.**(-k), .125, .25
    lower = delta*ell
    s = ell*2.**np.arange(k+1)
    split = np.minimum(upper, ell/s)
    weights = (2*np.sqrt(s/ell)*(np.sqrt(split)-math.sqrt(lower) +
               (ell/s)*(1./np.sqrt(split)-1./math.sqrt(upper))))
    check((weights > 0.).all() and max(weights) <= 4., "integral weights")
    constrained = []
    for rank_ratio in (1., k**2, 2.**(.25*k)):
        factor = np.sqrt(np.minimum(1., rank_ratio*ell/s))
        check(norm(factor)**2 <= 2.+math.log2(rank_ratio)+1.e-10, "dyadic gain")
        constrained.append(norm(weights*factor))
    check(constrained[0] <= 4.*math.sqrt(2.) + 1.e-10, "rank X squared")
    return (k, norm(weights), *constrained)


def check_reproduction():
    """Check the two-filter identity with an exact radial test multiplier.

    The test profile is proportional to (1-r^2)^4 inside the unit ball.
    After angular integration its transform uses sin(x)/x.
    """
    radial_nodes, radial_w = np.polynomial.legendre.leggauss(96)
    radius = .5*(radial_nodes+1.)
    weight = radial_w*radius**2*(1.-radius**2)**4
    weight /= np.sum(weight)
    steps, quadrature = np.polynomial.legendre.leggauss(144)
    steps = .5*(steps+1.)
    quadrature *= .5

    def response(freq, factors):
        u = freq*factors[:, None]*radius[None, :]
        sinc = np.sinc(u/math.pi)
        return sinc @ weight, (np.cos(u)-sinc) @ weight

    errors, control = [], []
    for omega in (.05, .5, 2., 6., 13., 29., 52.):
        for top in (1., 1.5, 2.):
            s = top*np.append(steps, 1.)
            base, derivative = response(omega, s)
            doubled, doubled_derivative = response(omega, 2*s)
            b = (4.*base-doubled)/3.
            db = (4.*derivative-doubled_derivative)/3.
            value = b[-1]**2-2.*np.dot(quadrature, b[:-1]*db[:-1]/steps)
            errors.append(abs(1.-value))
            control.append(abs(1.-b[-1]**2))
    check(max(errors) < 2.e-10, "two-filter identity")
    # Moment cancellation of degree two in (4 M_s - M_2s) / 3.
    check(4*1**2-2**2 == 0 and 4*1**4-2**4 != 0, "filter moments")
    return len(errors), max(errors), max(control)


def main():
    rng = np.random.default_rng(828275)
    tests = []
    for d, n, full in ((8, 4, 1), (8, 4, 2), (10, 4, 2), (10, 5, 2),
                       (12, 5, 3), (12, 6, 3)):
        for copies in (1, 3):
            for scale in (.05, .5, 1.):
                tests.append(trial(d, n, full, copies, scale, rng))
    maximum = lambda name: max(row[name] for row in tests)
    check(maximum("premature") > 1.e-5, "premature covariance compression")
    check(maximum("connected") > 1.e-5, "nonzero connected part")
    check(min(r["noncommute"] for r in tests) > .1, "noncommuting projections")
    subset_count, tight = check_ranks()
    nf, ef, algebraic = check_reproduction()
    rows = [label_norms(k) for k in (8, 16, 32, 64, 128, 256, 512)]
    with Path("active.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["k", "uncompressed", "R_equals_X2", "R_equals_X2_k2",
                         "R_equals_X_to_2_plus_1_over_4"])
        for k, *row in rows:
            writer.writerow([k]+[f"{v:.10f}" for v in row])
    lines = [
        "Checks for Active-Rank-and-Ordered-Pairs.tex",
        f"Full fermionic sectors, count and state choices  {len(tests)}",
        f"Maximum identity discrepancy  {maximum('residual'):.6e}",
        f"Maximum reconstructed square discrepancy  {maximum('square'):.6e}",
        f"Maximum polarization discrepancy  {maximum('polarization'):.6e}",
        f"Maximum connected magnitude  {maximum('connected'):.6e}",
        f"Maximum change on compressing raw covariance  {maximum('premature'):.6e}",
        f"Minimum commutator norm of A and P  {min(t['noncommute'] for t in tests):.6e}",
        f"Subsets of angular labels checked exactly  {subset_count}",
        f"Subsets saturating the relaxation  {tight}",
        "Hydrogenic shell multiplicities checked  256",
        f"Two-filter reconstruction cases  {nf}",
        f"Maximum two-filter discrepancy  {ef:.6e}",
        f"Maximum discrepancy omitting the integral  {algebraic:.6e}",
        f"Ranks and spectral scales in active.csv  {len(rows)}",
        "PASS. Finite checks only. No test of the continuum coefficient."
    ]
    report = "\n".join(lines)+"\n"
    Path("active.log").write_text(report, encoding="utf-8", newline="\n")
    print(report, end="")


if __name__ == "__main__":
    main()
