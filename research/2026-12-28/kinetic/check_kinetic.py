#!/usr/bin/env python3
"""Finite consistency tests for Kinetic-Excess-and-Vanishing-Coupling.tex.

Python 3.10+ and NumPy. No arguments, remote access or input files.
This script writes kinetic.csv and kinetic.log in the working directory.
"""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import csv
import math
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from numpy.linalg import norm

TOL = 4e-11


def check(q):
    if not q:
        raise ArithmeticError("finite identity or inequality failed")


def star(u):
    return u.T.conj()


def cmat(rng, n, m):
    return rng.normal(size=(n, m))+1j*rng.normal(size=(n, m))


def dproj(mask):
    return np.diag(np.asarray(mask, dtype=float))


def spectral(vectors, weights):
    return (vectors*weights)@star(vectors)


def tr(a):
    return np.trace(a).real


def root(a):
    t, u = np.linalg.eigh(a)
    check(t.min() > -TOL)
    return spectral(u, np.sqrt(np.maximum(t, 0)))


class Sector:
    """Exterior representation of arbitrary (possibly non-Hermitian) counts."""
    def __init__(self, d, n, psi):
        basis = list(combinations(range(d), n))
        smaller = {row: i for i, row in enumerate(combinations(range(d), n-1))}
        self.psi = psi/norm(psi)
        check(psi.shape[0] == len(basis))
        self.ann = np.zeros((d, len(smaller), len(basis)))
        for col, row in enumerate(basis):
            for j, e in enumerate(row):
                self.ann[e, smaller[row[:j]+row[j+1:]], col] = (-1)**j
        self.ap = self.ann @ self.psi
        a = self.ap.reshape(d, -1)
        self.g = a@star(a)
        self.holes = np.eye(d)-self.g
        self.sqrtg, self.sqrth = root(self.g), root(self.holes)
        check(abs(tr(self.g)-n) < TOL)

    def count(self, u):
        middle = (u@self.ap.reshape(len(u), -1)).reshape(self.ap.shape)
        return np.sum(self.ann.transpose(0, 2, 1)@middle, axis=0)

    def centered(self, u):
        return self.count(u)-np.trace(self.g@u)*self.psi

    def rev(self, u):
        return norm(self.centered(star(u)))+norm(self.sqrtg@u@self.sqrth)

    def connected(self, u, v):
        cov = np.vdot(self.centered(star(u)), self.centered(v))
        return cov-np.trace(self.g@u@self.holes@v)


def frozen_example():
    # Filled mode 0. For the two identical factors |0>, the centered
    # count and hole estimate vanish. The raw adjoint count has norm one.
    psi = np.zeros((6, 1), complex)
    psi[0, 0] = 1
    sector = Sector(4, 2, psi)
    op = dproj([1, 0, 0, 0])
    check(norm(sector.count(op)) == 1 and sector.rev(op) == 0)


def finite_transitions():
    rng = np.random.default_rng(2812127)
    energies = np.array([-.97, -.54, -.24, -.08, .07, .26, .52, .94])
    k = np.diag(energies)
    d, n = 8, 4
    steps = [.1, .2, .4, .8]
    errs = []
    upper = lower = tests = heights = 0
    ratios = []
    gaps = []
    commutators = []
    for trial in range(8):
        psi = cmat(rng, math.comb(d, n), 1+trial%3)
        sec = Sector(d, n, psi)
        z = np.linalg.qr(cmat(rng, d, d))[0]
        f = spectral(z, rng.uniform(.05, .93, d))
        chi = spectral(z, rng.uniform(.1, 1, d))
        omega = spectral(z, rng.uniform(.78, 1.1, d))
        b = cmat(rng, d, d)
        pert = .045*(b+star(b))
        for c in [-1.1, -.38, -.04, .46, 1.25]:
            hs = k+c*np.eye(d)+pert
            h, vectors = np.linalg.eigh(hs)
            commutators.append(norm(k@hs-hs@k))
            energy = tr(sec.g@spectral(vectors, np.maximum(h, 0)))
            energy += tr(sec.holes@spectral(vectors, np.maximum(-h, 0)))
            prev = np.zeros((d, d), complex)
            total = 0j
            paid = 0.
            for i, s in enumerate(steps):
                neg = energies < -s
                pos = energies > s
                if i+1 < len(steps):
                    neg &= energies >= -2*s
                    pos &= energies <= 2*s
                up = spectral(vectors, h > s/8)
                down = spectral(vectors, h < -s/8)
                paid += s*(tr(sec.g@up)+tr(sec.holes@down))
                blocks = [
                    ((energies >= -.1) & (energies <= s), neg),
                    (pos, (energies <= .1) & (energies >= -2*s))
                ]
                ci = np.zeros_like(prev)
                good = np.zeros_like(prev)
                col_bound = 0.
                for plus, minus in blocks:
                    if not plus.any() or not minus.any():
                        continue
                    yp, ym = dproj(plus), dproj(minus)
                    ci += yp@f@ym
                    if i == 0:
                        continue
                    tests += 1
                    # One endpoint is separated in the correct direction.
                    take_top = energies[plus].min()+c >= s/4
                    if take_top:
                        upper += 1
                        sel, other = up, yp
                        a, b = up@yp@root(f), ym@root(f)
                    else:
                        lower += 1
                        check(energies[minus].max()+c <= -s/4)
                        sel, other = down, ym
                        a, b = yp@root(f), down@ym@root(f)
                    bad = np.eye(d)-sel
                    piece = a@star(b)
                    good += piece
                    bound = 2*min(norm(sec.sqrtg@a)*norm(b),
                                  norm(a)*norm(sec.sqrth@b))
                    check(sec.rev(piece) <= bound+TOL)
                    col_bound += bound
                    weighted = omega@chi@other
                    residual = hs@weighted-weighted@(k+c*np.eye(d))
                    gap_ratio = s*norm(bad@weighted)/(
                        8*max(norm(bad@residual), 1.e-20))
                    check(gap_ratio <= 1+TOL)
                    gaps.append(gap_ratio)
                partner = 2*prev+ci
                lam = sec.connected(ci, partner)
                total += lam
                errs.append(abs(lam-sec.connected(partner, ci)))
                if i > 0 and norm(ci) > 0:
                    rem = ci-good
                    check(sec.rev(good) <= col_bound+TOL)
                    rhs = sec.rev(good)*norm(partner)+sec.rev(partner)*norm(rem)
                    rhs += sec.rev(partner)*(sec.rev(ci)+2*sec.rev(good))
                    check(abs(lam) <= rhs+TOL)
                    ratios.append(abs(lam)/max(rhs, 1.e-20))
                prev += ci
            errs.append(abs(total-sec.connected(prev, prev)))
            check(paid <= 16*energy+TOL)
            heights += 1
    check(max(errs) < TOL and min(commutators) > .01)
    check(min(upper, lower) > 0)
    return [
        f"Noncommuting spectral pairs  {heights}",
        f"Separated upper and lower endpoints  {upper} and {lower}",
        f"Total endpoint tests  {tests}",
        f"Maximum symmetry and ordering error  {max(errs):.3e}",
        f"Minimum commutator norm  {min(commutators):.6f}",
        f"Maximum gap ratio  {max(gaps):.6f}",
        f"Maximum split inequality ratio  {max(ratios):.6f}",
        "Identical factors in a filled mode  raw count 1, centered hole bound 0",
    ]


def dual_tail():
    """An unbounded negative mode outside the retained region.

    Modes 0 and 1 are full, mode 2 is fractional. The omitted full mode 0
    rotates slightly into an empty direction 3. The principal block of
    the negative part has a large eigenvalue, but the compressed error
    and the exact excess of the reference tend to zero.
    """
    g = np.diag([1., 1., .5, 0., 0.])
    retained = dproj([0, 1, 0, 0, 0])
    compact = dproj([0, 1, 1, 1, 1])
    errs = []
    for k in range(2, 16):
        j = 2**k
        angle = 1./j
        u = np.eye(5)
        u[0, 0] = u[3, 3] = math.cos(angle)
        u[0, 3] = -math.sin(angle)
        u[3, 0] = math.sin(angle)
        e = np.array([-j, -2., 0., 1., 3.])
        neg = spectral(u, np.maximum(-e, 0))
        pos = spectral(u, np.maximum(e, 0))
        budget = tr(pos@g)+tr(neg@(np.eye(5)-g))
        b = tr(retained@neg)
        cost = norm(compact@neg@compact-b*retained, ord="nuc")
        check(abs(b-2) < TOL and cost <= budget+TOL and budget < 2/j)
        check(norm(neg, ord=2) >= j-1.e-9)
        errs.append(cost)
    check(errs[-1] < errs[0]*.001)
    return f"Compressed negative block at j=32768  error {errs[-1]:.3e}"


def sums():
    # Dyadic labels s/ell=2^i in the central part of one unit chart.
    rows = []
    for k in (12, 16, 20, 28, 40, 56, 80, 112, 160):
        ell = 2.**(-k)
        big_l = 1+3*k*math.log(2)
        start = math.ceil(2*math.log2(big_l))
        end = k-4
        costs = []
        weights = []
        for i in range(start, end+1):
            factor = 2.**i
            s = ell*factor
            costs.append(big_l/factor+1./math.sqrt(factor))
            # Integral t^-1/2 min(1,ell/(s*t)), 0<t<1.
            cut = 1./factor
            value = 2*math.sqrt(cut)+2*cut*(1/math.sqrt(cut)-1)
            weights.append(math.sqrt(factor)*value)
        zeta = big_l*sum(costs)
        top = max(weights, default=0.)
        check(top <= 4+TOL)
        check(zeta <= 2+1/(1-2**(-.5))+TOL)
        rows.append((k, f"{big_l:.6f}", len(costs), f"{zeta:.8f}",
                     f"{top:.9f}"))
    # Check the exact inequality at dyadic spectral energies, with and
    # without threshold equality, using rational arithmetic only.
    cutoffs = [Q(1, 2**i) for i in range(80)]
    tests = 0
    for i in range(100):
        for m in (Q(1), Q(7, 8), Q(11, 8)):
            x = m/Q(2**i)
            check(sum(t for t in cutoffs if t < 8*x) <= 16*x)
            tests += 1
    with Path("kinetic.csv").open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["log2_X", "L", "middle_labels", "L_times_sum_zeta",
                         "max_normalized_time_weight"])
        writer.writerows(rows)
    return [
        f"Exact scalar payment tests  {tests}",
        f"Chart checks in kinetic.csv  {len(rows)}",
    ]


def main():
    frozen_example()
    lines = ["Checks for Kinetic-Excess-and-Vanishing-Coupling.tex"]
    lines.extend(finite_transitions())
    lines.append(dual_tail())
    lines.extend(sums())
    lines.append("PASS. Finite algebra and scale checks only.")
    report = "\n".join(lines)+"\n"
    Path("kinetic.log").write_bytes(report.encode("utf-8"))
    print(report, end="")


if __name__ == "__main__":
    main()
