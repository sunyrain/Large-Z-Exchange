"""First-endpoint allocation of the screened-projector Fock integral (B1 and B2).

Two opposite recurrences distribute each off-diagonal pair to both endpoints.
This implementation checks its integral against the archived scalar recurrence.
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from math import pi, log, sqrt
import numpy as np
from numba import njit
from threadpoolctl import threadpool_limits
from projector import angular, CX, orbitals, screen, HERE
from summarize import save

RADII = (.05, .2, 1., 4.)
MESH = (.005, .0025, .00125)
SIZES = (512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 12288, 16384, 24576, 32768)


@njit(nogil=True)
def apply_pair(g, f, same, xinv, decay, coeff):
    n = len(xinv)
    out = np.zeros(n)
    for i in range(len(g)):
        for j in range(i+1 if same else len(f)):
            p = g[i]*f[j]*xinv
            factor = 1. if same and i == j else 2.
            # Trim only ends with negligible products. A direct test checks this threshold.
            lo, hi = 0, n
            while lo < n and abs(p[lo]) < 1.e-24:
                lo += 1
            while hi > lo and abs(p[hi-1]) < 1.e-24:
                hi -= 1
            for k in range(len(decay)):
                d = decay[k]
                c = coeff[k]*factor
                carry = 0.
                for u in range(lo, hi):
                    carry = p[u] + d*carry
                    out[u] += c*p[u]*carry
                carry = 0.
                for u in range(hi-1, lo-1, -1):
                    out[u] += c*p[u]*(d*carry)
                    carry = p[u] + d*carry
    return out


def test_pair():
    ds = .05
    x = np.exp(np.arange(-4., 4., ds))
    g = np.random.default_rng(82).normal(size=(3, len(x)))
    f = np.random.default_rng(81).normal(size=(2, len(x)))
    ks = np.array([0, 3, 13])
    c = np.array([1., .4, .2])
    direct = np.zeros((len(x), len(x)))
    for k, weight in zip(ks, c):
        direct += weight*(np.minimum.outer(x, x)/np.maximum.outer(x, x))**k/np.maximum.outer(x, x)
    for other, same in [(g, True), (f, False)]:
        expect = (direct*(g.T@g)*(other.T@other)).sum(1)*(1 if same else 2)
        actual = apply_pair(g, other, same, 1/np.sqrt(x), np.exp(-(ks+.5)*ds), c)
        np.testing.assert_allclose(actual, expect, rtol=1.e-11, atol=1.e-10)


def cutoff(y):
    """Smooth decreasing transition from one at y=1 to zero at y=2."""
    t = np.clip(y-1., 1.e-12, 1.-1.e-12)
    a, b = np.exp(-1/t), np.exp(-1/(1-t))
    return b/(a+b)


def weights(x):
    cuts = [np.ones_like(x), *(cutoff(x/r) for r in RADII), np.zeros_like(x)]
    # Order from the core through successive annuli to the exterior.
    regions = [cuts[1], *[cuts[i+1]-cuts[i] for i in range(1, len(RADII))], 1-cuts[-2]]
    assert np.allclose(sum(regions), 1.) and min(t.min() for t in regions) >= -1.e-14
    return np.array(regions)


def evaluate(solution, z, ds, pool, left=-18., right=10., occupied=None):
    s = np.linspace(left, right, int(round((right-left)/ds))+1)[1:-1]
    x = np.exp(s)
    chi = np.exp(solution(s)[0])
    shells, levels, err = orbitals(z, x, chi, ds)
    if occupied is not None:
        # Follow exactly the radial quantum numbers resolved on the finer grids.
        # Coarser discretizations can place additional shells below zero.
        assert len(occupied) <= len(shells)
        assert all(len(shells[l]) >= n for l, n in enumerate(occupied))
        shells = [shells[l][:n] for l, n in enumerate(occupied)]
    xinv = 1/np.sqrt(x)
    charge = np.zeros_like(x)
    jobs = []
    for ell, g in enumerate(shells):
        charge += 2*(2*ell+1)*(g*g).sum(0)
        for m in range(ell+1):
            ks = np.arange(ell-m, ell+m+1, 2)
            c = np.array([angular(ell, m, int(k)) for k in ks])*(2*ell+1)*(2*m+1)
            jobs.append((g, shells[m], ell == m, xinv, np.exp(-(ks+.5)*ds), c))
    jobs.sort(key=lambda args: len(args[0])*len(args[1])*len(args[-1]), reverse=True)
    row = sum(pool.map(lambda args: apply_pair(*args), jobs))
    lda = CX*(charge/(4*pi*x**3*ds))**(4/3)*(4*pi*x**3*ds)
    result = weights(x)@(row-lda)*(108*pi*pi*z**(-2/3))
    return round(charge.sum()), result


def flux(solution):
    # -Delta V/(4*pi), including the radial volume and logarithmic ds.
    s = np.linspace(-20., 18., 76001)
    x = np.exp(s)
    chi = np.exp(solution(s)[0])
    dm = (8*sqrt(2)/(3*pi))*(x*chi)**1.5
    return np.trapz(weights(x)*dm, x=s, axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    test_pair()
    solution, _ = screen()
    mu = flux(solution)
    assert abs(mu.sum()-1.) < 1.e-8
    expected = -4*mu
    expected[0] += 21
    labels = ["core", "inner", "middle", "outer", "exterior"]
    inputs = {}
    for filename in ["meshes.csv", "large_meshes.csv"]:
        with (HERE/filename).open() as f:
            for row in csv.DictReader(f):
                if float(row["left"]) == -18 and float(row["right"]) == 10:
                    inputs[int(row["Z"]), float(row["ds"])] = (int(row["rank"]), float(row["coefficient"]))
    table, rows, sensitivity = [], [], []
    with ThreadPoolExecutor(args.workers) as pool:
        for z in SIZES:
            grids = []
            for ds in MESH:
                rank, y = evaluate(solution, z, ds, pool)
                count, coeff = inputs[z, ds]
                err = abs(sum(y)/log(z)-coeff)
                assert rank == count and err < 1.e-6, (z, ds, err)
                grids.append(y)
                rows.append(dict(Z=z, rank=rank, ds=ds, discrepancy=err,
                                 **dict(zip(labels, y, strict=True))))
            first = (4*grids[1]-grids[0])/3
            last = (4*grids[2]-grids[1])/3
            table.append(dict(Z=z, rank=rank, **dict(zip(labels, last, strict=True)),
                              total=sum(last), max_refinement=max(abs(first-last))))
            print(z, np.round(last, 5), flush=True)
    for low in (512, 1024, 2048, 4096, 8192, 12288):
        selected = [r for r in table if r["Z"] >= low]
        x = np.log([r["Z"] for r in selected])
        for name, theory, mass in zip([*labels, "total"], [*expected, 17.], [*mu, 1.], strict=True):
            y = np.array([r[name] for r in selected])
            a, b = np.polyfit(x, y, 1)
            sensitivity.append(dict(region=name, first_Z=low, last_Z=SIZES[-1], n=len(x),
                                    screening_mass=mass, predicted_slope=theory, slope=a,
                                    intercept=b, rms=np.sqrt(np.mean((y-a*x-b)**2))))
    save("annular_meshes.csv", rows)
    save("annular_exchange.csv", table)
    save("annular_slopes.csv", sensitivity)


if __name__ == "__main__":
    with threadpool_limits(1):
        main()
