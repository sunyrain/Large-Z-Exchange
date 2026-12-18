"""Cross-check the saved outer grid families and negative ranks.
No eigenfunctions or Slater integrals are re-evaluated in this script.
For a standard-library-only run of all extrapolations omit --ranks.
"""
import csv
import sys
from collections import defaultdict
from math import fsum, isclose, log, sqrt
from pathlib import Path

BASE = Path(__file__).resolve().parents[2] / "experiments"
PARTS = ("core", "inner", "middle", "outer", "exterior")


def load(name):
    with (BASE / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def check(cond, *detail):
    if not cond:
        raise ValueError(detail)


def match(row, key, value):
    check(isclose(float(row[key]), value, rel_tol=1e-10, abs_tol=1e-9),
          row, key, value)


def ols(rows, region):
    x = [log(z) for z, v in rows]
    y = [v[region] for z, v in rows]
    ax, ay = fsum(x)/len(x), fsum(y)/len(y)
    slope = fsum((s-ax)*(t-ay) for s, t in zip(x, y))/fsum((s-ax)**2 for s in x)
    intercept = ay-slope*ax
    rms = sqrt(fsum((slope*s+intercept-t)**2 for s, t in zip(x, y))/len(x))
    return slope, intercept, rms


def extrapolate(z, rows, target):
    a, b, c = [float(r["ds"]) for r in rows]
    check(a == 2*b == 4*c and all(r["rank"] == target["rank"] for r in rows), z)
    est = {k: fsum(w*float(r[k]) for w, r in zip((1, -20, 64), rows))/45
           for k in PARTS}
    est["total"] = fsum(est.values())
    est["outside"] = est["total"]-est["core"]
    est["C"] = est["total"]/log(z)
    for k, v in est.items():
        match(target, k, v)
    return est


def high_tables(name):
    data = defaultdict(list)
    for r in load(name + "_meshes"):
        data[int(r["Z"])].append(r)
    expected = {int(r["Z"]): r for r in load(name + "_exchange")}
    g = (sqrt(5)-1)/2
    charges = ([32768,49152,65536,98304,131072,196608,262144] if name == "extended"
               else [round((32+2*(i+((i+1)*g % 1)))**3) for i in range(16)])
    check(sorted(data) == sorted(expected) == charges, name)
    values = [(z, extrapolate(z, data[z], expected[z])) for z in charges]
    print(f"{name}  {len(values)} charges")
    for col in ("core", "outside", "total"):
        beta = ols(values, col)
        leave = [ols(values[:j]+values[j+1:], col)[0] for j in range(len(values))]
        print(f"  {col:8s} slope {beta[0]:.9f}, rms {beta[2]:.9f}, "
              f"leave-one-out {min(leave):.9f}..{max(leave):.9f}")
    rows = load(name + "_slopes")
    check(len(rows) == 28, "windows")
    for r in rows:
        v = [(z, ys) for z, ys in values if int(r["first_Z"]) <= z <= int(r["last_Z"])]
        check(int(r["n"]) == len(v), r)
        for key, val in zip(("slope", "intercept", "rms"), ols(v, r["region"])):
            match(r, key, val)
    if name == "extended":
        fine = {int(r["Z"]): r for r in load("high_grid")}
        fourth = {int(r["Z"]): r for r in load("high_check")}
        refined = [(z, extrapolate(z, data[z][1:]+[fine[z]], fourth[z])) for z in charges]
        diff = max(abs(s["total"]-r["total"]) for (_,s), (_,r) in zip(values,refined))
        print("  maximum change of total Y after grid replacement", diff)
        print("  fourth-grid fitted slope", ols(refined,"total")[0])
        print("  Z=262144 original / refined C", values[-1][1]["C"], refined[-1][1]["C"])
    return data


def verify_ranks(sets):
    import numpy as np
    from numba import njit
    from scipy.integrate import solve_bvp

    # Longer interval than the archived screening solve. Use the cusp Robin
    # condition at -25 and the limiting logarithmic derivative at +20.
    mesh = np.linspace(-25, 20, 901)
    coef = 8*sqrt(2)/(3*np.pi)
    def ode(s, y):
        a, p = y
        return np.stack((p,p*(1-p)+coef*np.exp(1.5*s+a/2)))
    def bc(a,b):
        return np.array([a[0]-a[1]+2*coef*np.exp(1.5*mesh[0])/3, b[1]+3])
    q = np.exp(mesh)/(12/coef)**(2/3)
    init = np.stack((-3*np.log1p(q), -3*q/(1+q)))
    sol = solve_bvp(ode,bc,mesh,init,tol=1e-10,max_nodes=100000)
    check(sol.success, sol.message)
    print("  independent screening BVP nodes", len(sol.x),
          "max residual", max(sol.rms_residuals))

    @njit
    def sturm(xchi, z, ds):
        # Signs of successive principal determinants at threshold. No
        # divisions by LDL pivots. Rescale every 64 steps to keep both
        # components representable. The positive mass metric does not
        # affect inertia at E=0.
        alpha = 2*z**(2/3)
        vals = []
        for ell in range(256):
            ang = (ell+.5)**2
            if ang >= alpha*xchi.max():
                break
            prev, curr, sign, neg = 0., 1., 1, 0
            for i in range(len(xchi)):
                nxt = (2+ds*ds*(ang-alpha*xchi[i]))*curr-prev
                if nxt*sign < 0:
                    sign = -sign
                    neg += 1
                prev, curr = curr, nxt
                if i % 64 == 63:
                    scale = max(abs(prev),abs(curr))
                    prev, curr = prev/scale, curr/scale
            vals.append(neg)
        while vals and vals[-1] == 0:
            vals.pop()
        return vals

    samples = {}
    def count(z, step, edge):
        key = step, edge
        if key not in samples:
            lo, hi = (-23.,14.) if edge else (-22.,13.)
            s = np.linspace(lo, hi, round((hi-lo)/step)+1)[1:-1]
            samples[key] = np.exp(s+sol.sol(s)[0])
        n = sturm(samples[key], z, step)
        return sum((4*j+2)*v for j,v in enumerate(n)), n
    raw, corrected, finer = 0, 0, 0
    for data in sets:
        for z, rows in data.items():
            target, shells = count(z, .00015625, True)
            for r in rows:
                rank, coarse = count(z, float(r["ds"]), False)
                check(int(r["raw_rank"]) == rank and int(r["rank"]) == target, z, rank, target)
                check(len(coarse) >= len(shells) and all(x >= y for x,y in zip(coarse,shells)), z)
                raw += 1
                corrected += rank != target
            check(coarse == shells, z, "finest occupied vector")
            check(count(z,.0003125,False) == (target,shells), z, "fine mesh")
            finer += 1
    for r in load("high_grid"):
        z = int(r["Z"])
        check(count(z,float(r["ds"]),True) == count(z,.00015625,True), z, "fourth mesh")
    print("  raw ranks", raw, "coarse ranks needing correction", corrected,
          "stable fine shell vectors", finer)


if __name__ == "__main__":
    groups = [high_tables(n) for n in ("extended","stratified")]
    print("PASS  23 extrapolations, 56 regional fits and 7 extra grids")
    if "--ranks" in sys.argv:
        verify_ranks(groups)
        print("PASS  threshold counts by determinant sign changes")
