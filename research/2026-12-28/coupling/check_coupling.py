#!/usr/bin/env python3
"""Finite checks only, for Opposite-Spins-at-Fixed-Density.tex.

Python 3.10+ and NumPy. No data files. Regenerates coupling.csv and
coupling.log in the current directory. The finite Slater tests use rational
arithmetic. The periodic counts use rounded FFTs with selected direct counts.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import csv
import math
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * v * det([b[:j] + b[j+1:] for b in a[1:]])
               for j, v in enumerate(a[0]))


def inv(a):
    n = len(a)
    fac = det(a)
    assert fac > 0
    return [[F((-1)**(i+j)*det([b[:i] + b[i+1:] for b in a[:j]+a[j+1:]]), fac)
             for j in range(n)] for i in range(n)]


def matvec(v, x):
    return [sum(a*b for a, b in zip(row, x)) for row in v]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def bilinear(x, v, y):
    return dot(x, matvec(v, y))


def law(columns):
    """A discrete Slater determinant, possibly in a nonorthonormal basis."""
    n, k = len(columns[0]), len(columns)
    rows = [list(r) for r in zip(*columns)]
    gram = [[dot(f, g) for f in columns] for g in columns]
    gi = inv(gram)
    proj = [[bilinear(r, gi, s) for s in rows] for r in rows]
    marg = [proj[i][i] for i in range(n)]
    cov = [[(marg[i] if i == j else 0)-proj[i][j]**2
            for j in range(n)] for i in range(n)]
    xs = list(combinations(range(n), k))
    prob = [F(det([rows[j] for j in a])**2, det(gram)) for a in xs]
    occ = [[int(j in a) for j in range(n)] for a in xs]
    assert sum(prob) == 1
    assert all(dot(prob, [a[i] for a in occ]) == marg[i] for i in range(n))
    assert all(dot(prob, [(a[i]-marg[i])*(a[j]-marg[j]) for a in occ])
               == cov[i][j] for i in range(n) for j in range(n))
    return prob, occ, marg, cov


def finite_slater():
    n = 7
    up = [[1, 2, 1, 3, 1, 1, 2], [2, 0, -2, 3, -1, -2, 1]]
    down = [[1, 2, 2, 1, 1, 2, 1], [1, 3, -1, 2, -2, 1, 0],
            [0, 1, 2, -2, -1, 2, -3]]
    px, x, mx, cx = law(up)
    py, y, my, cy = law(down)
    nx, ny = len(px), len(py)
    assert (nx, ny) == (21, 35)
    # A positive kernel, V_ij=int_0^1 s^|i-j| ds.
    v = [[F(1, 1+abs(i-j)) for j in range(n)] for i in range(n)]
    fset = [[1, -1, 1, -1, 1, -1, 1], [0, 2, 1, -1, -2, -1, 0],
            [-2, 1, -1, 2, 1, 1, 0]]
    weights = [F(3, 4), F(1, 3), F(1, 2)]
    energy = [[bilinear(a, v, b) for b in y] for a in x]
    score = [[F(0) for _ in y] for _ in x]
    linear = diff_cost = F(0)
    for f, w in zip(fset, weights):
        fx = [dot(f, a)-dot(f, mx) for a in x]
        fy = [dot(f, b)-dot(f, my) for b in y]
        assert dot(px, fx) == dot(py, fy) == 0
        ax, ay = matvec(cx, f), matvec(cy, f)
        assert dot(px, [a*a for a in fx]) == dot(f, ax)
        assert dot(py, [a*a for a in fy]) == dot(f, ay)
        for i in range(nx):
            for j in range(ny):
                score[i][j] += w*fx[i]*fy[j]
        plus = [a+b for a, b in zip(ax, ay)]
        minus = [a-b for a, b in zip(ax, ay)]
        mixed = bilinear(ax, v, ay)
        assert 4*mixed == bilinear(plus, v, plus)-bilinear(minus, v, minus)
        diff_cost += w*bilinear(minus, v, minus)
        linear += w*mixed

    def expected(tbl):
        return dot(px, [dot(py, row) for row in tbl])

    def energy_mean(tbl):
        return expected([[a*b for a, b in zip(u, r)] for u, r in zip(energy, tbl)])

    assert expected(score) == 0 and energy_mean(score) == linear > 0
    assert diff_cost > 0
    clip = [[min(F(1), max(-F(1), a)) for a in row] for row in score]
    given_x = [dot(py, row) for row in clip]
    given_y = [dot(px, col) for col in zip(*clip)]
    mean = expected(clip)
    assert mean == dot(py, given_y)
    raw = max(abs(m) for m in given_x+given_y)
    assert raw > 0
    d = [[clip[i][j]-given_x[i]-given_y[j]+mean for j in range(ny)]
         for i in range(nx)]
    clipped = energy_mean(d)
    assert clipped > 0
    tests = 0
    for t in [F(0), F(1, 8), F(1, 3), F(1, 2), F(1)]:
        tilt = [[1-t*m/8 for m in row] for row in d]
        assert all(F(1, 2) <= m <= F(3, 2) for row in tilt for m in row)
        assert all(dot(py, row) == 1 for row in tilt)
        assert all(dot(px, col) == 1 for col in zip(*tilt))
        assert expected(tilt) == 1
        assert expected(energy)-energy_mean(tilt) == t*clipped/8
        tests += len(given_x)+len(given_y)
    return [
        f"Position configurations per spin  {nx} and {ny}",
        f"Mixed covariance energy before clipping  {float(linear):.9f}",
        f"Sum of squared Coulomb differences  {float(diff_cost):.9f}",
        f"Maximum absolute conditional mean after raw clipping  {float(raw):.9f}",
        f"Conditional tests after projection  {tests} exact",
        f"Energy drop at t=1  {float(clipped/8):.9f}",
    ]


def torus(radius):
    """Count momenta escaping a translated Fermi ball on the 2pi-torus."""
    r = radius
    n = 3*r
    axis = np.arange(n, dtype=np.int32)
    axis = np.minimum(axis, n-axis)**2
    keep = (axis[:, None, None]+axis[None, :, None]+axis[None, None, :]) <= r*r
    particles = int(keep.sum())
    spectrum = np.fft.rfftn(keep.astype(np.float64))
    overlap = np.fft.irfftn((spectrum*spectrum.conj()).real, s=keep.shape, axes=(0, 1, 2))
    del spectrum
    gap = float(np.max(np.abs(overlap-np.rint(overlap))))
    assert gap < 1.e-6
    assert int(round(overlap[0, 0, 0])) == particles
    # Unit shift has one escaping lattice point per nonempty transverse slice.
    unit = int((axis[:, None]+axis[None, :] <= r*r).sum())
    assert particles-int(round(overlap[1, 0, 0])) == unit
    j = np.arange(-r//2, r//2+1, dtype=np.int32)
    sq = j**2
    shell = sq[:, None, None]+sq[None, :, None]+sq[None, None, :]
    counts = particles-np.rint(overlap[np.ix_(j, j, j)]).astype(np.int64)
    del overlap
    # Compare three representatives in each band to direct integer counting.
    p0 = np.arange(-r, r+1, dtype=np.int32)
    ball = np.column_stack(np.nonzero((p0[:, None, None]**2
                                       + p0[None, :, None]**2
                                       + p0[None, None, :]**2) <= r*r))-r
    assert len(ball) == particles
    rows, checks = [], 1
    k = 1
    while 4*k <= r:
        mask = (shell >= k*k) & (shell < 4*k*k)
        indexes = np.column_stack(np.nonzero(mask))
        for b in (0, len(indexes)//3, 2*len(indexes)//3):
            z = indexes[b]
            shift = j[z]
            outside = int((np.sum((ball+shift)**2, axis=1) > r*r).sum())
            assert int(counts[tuple(z)]) == outside
            checks += 1
        variance = counts[mask].astype(np.float64)
        size = shell[mask].astype(np.float64)
        assert np.all(variance > 0)
        # These modest radii check unit weights on additional bands below
        # the asymptotic cutoff. The reported kernel has multiplier 1/|p|^2.
        q = k/r
        a = r**(-5)*q**(-3)
        slope = float(a*np.sum(variance**2/size)/r**2)
        kin = float(2*particles*a*a*np.sum(size*variance)/r)
        score_var = float(a*a*np.sum(variance**2))
        ratio = float(np.mean(variance/np.sqrt(size))/r**2)
        assert min(slope, kin, score_var) > 0
        rows.append((r, k, len(size), particles, f"{ratio:.8f}",
                     f"{slope:.8f}", f"{kin:.8f}", f"{score_var:.8f}"))
        k *= 2
    return rows, gap, checks


def main():
    lines = ["Checks for Opposite-Spins-at-Fixed-Density.tex"]
    lines.extend(finite_slater())
    all_rows = []
    largest_gap, integer_tests = 0, 0
    for r in (8, 12, 16, 24, 32, 40, 48):
        rows, gap, checked = torus(r)
        all_rows.extend(rows)
        integer_tests += checked
        largest_gap = max(largest_gap, gap)
    with Path("coupling.csv").open("w", newline="", encoding="utf-8") as out:
        table = csv.writer(out, lineterminator="\n")
        table.writerow(["R", "K", "frequencies", "N_per_spin",
                        "mean_var_over_abs_p_R2", "slope_over_R2",
                        "grad_energy_over_R", "score_variance"])
        table.writerows(all_rows)
    lines.extend([
        f"Periodic momentum bands  {len(all_rows)}",
        f"Direct integer checks of translated balls  {integer_tests}",
        f"FFT residual below 1e-6  {largest_gap < 1.e-6}",
        "PASS. Finite probability and normalization checks only.",
    ])
    report = "\n".join(lines)+"\n"
    Path("coupling.log").write_bytes(report.encode("utf-8"))
    print(report, end="")


if __name__ == "__main__":
    main()
