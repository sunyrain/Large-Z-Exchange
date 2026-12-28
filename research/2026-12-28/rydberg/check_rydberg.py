"""Certified checks of the joint Rydberg coefficient at tau = 1/20.

Python 3.10+ standard library. This script encloses limiting integrals and
does not compute the orbitals of an atom at any particular finite charge.
"""

from csv import writer
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

SCALE = 10**20
NR = 2048
NZ = 256


def require(flag, label):
    if not flag:
        raise ArithmeticError(label)


def ceil_ratio(n, m):
    return -(-n//m)


def root(n):
    x = isqrt(n*SCALE*SCALE)
    return Q(x, SCALE), Q(x+1, SCALE)


def inputs():
    g, t, h = [], [], []
    for x, y in zip(root(1509308377), root(733174301809)):
        g.append((2813231-5*x)/1679616)
        t.append((2*x-69821)/59049)
        h.append((y-809747)/393660)
    require(g[0] > g[1] and 0 < t[0] < t[1] < 1 and 0 < h[0] < h[1],
            "root bounds")
    values = [Q(1363969, 839808), Q(1363969, 839808)+Q(15, 256),
              Q(1449605, 839808), Q(14673197, 8398080)]
    jumps = [(Q(0), Q(0))]+[tuple(2*(e-x) for x in g) for e in values]
    jumps.append(tuple(2*(Q(2813231, 839808)-2*x) for x in g))
    require(all(x[1] < y[0] for x, y in zip(jumps, jumps[1:])), "ordering")
    require(Q("0.129") < jumps[1][0] < jumps[1][1] < Q("0.130"), "d")
    require(Q("0.246") < jumps[2][0] < jumps[2][1] < Q("0.247"), "d_s")
    require(3+2*h[1]**2 < Q("3.04"), "total amplitude")
    require(3*t[0] > 2*h[1], "upper singlet sign")
    pairs = []
    for q in (0, 1):
        w = []
        for i in (0, 1):
            j = 1-i
            w.append([(1+2*t[i]*h[i])**2*q/(1+3*t[j]**2),
                      Q(3, 2), Q(1, 2), Q(3, 2)*h[i]**2*(1-q),
                      h[i]**2*(Q(1-q, 2)+Q(2*q, 3)),
                      (3*t[i]-2*h[j])**2*q/(3*(1+3*t[j]**2))])
        pairs.append(list(zip(*w)))
    for groups in pairs:
        for lo, hi in groups:
            require(0 <= lo <= hi, "nonnegative weights")
    den = [sum(y[0] for y in pairs[1])-sum(x[1] for x in pairs[0]),
           sum(y[1] for y in pairs[1])-sum(x[0] for x in pairs[0])]
    num = [sum(t[0]*y[0]-t[1]*x[1] for t, x, y in zip(jumps, *pairs)),
           sum(t[1]*y[1]-t[0]*x[0] for t, x, y in zip(jumps, *pairs))]
    require(den[0] > 0 and Q("-0.00218") < num[0] < num[1] < Q("-0.00217"),
            "signs for angular monotonicity")
    return jumps, pairs, num


def pi_bounds():
    def arc(q, n=20):
        x = Q(1, q)
        lo = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
        return lo, lo+x**(2*n+1)/(2*n+1)
    a, b = arc(5), arc(239)
    return 16*a[0]-4*b[1], 16*a[1]-4*b[0]


def scaled(interval):
    return interval[0]*SCALE//1, -(-interval[1]*SCALE//1)


def step_exp(interval):
    # For each ionic group, bound exp(-2*b/(NR*tau)) by alternation.
    x = [40*s/NR for s in interval]
    require(0 <= x[0] <= x[1] < 1, "exponential step")
    poly = lambda z, n: sum((-z)**k/factorial(k) for k in range(n+1))
    return scaled((poly(x[1], 13), poly(x[0], 12)))


def grid_data(jumps, weights):
    steps = [step_exp(pair) for pair in jumps]
    powers = [(SCALE, SCALE)]*len(jumps)
    # For each radial node store bounds for the numerator and denominator
    # of W(s,q) at q=0 and q=1. Both are affine in q.
    tables = []
    for group in weights:
        for z in (False, True):
            bounds = [(block[0]*b[0], block[1]*b[1]) if z else block
                      for block, b in zip(group, jumps)]
            tables.append([scaled(w) for w in bounds])
    grid = []
    for _ in range(NR+1):
        node = []
        for table in tables:
            lo = sum(c[0]*p[0] for c, p in zip(table, powers))
            hi = sum(c[1]*p[1] for c, p in zip(table, powers))
            require(0 < lo <= hi, "positive affine endpoints")
            node.append((lo, hi))
        grid.append(node)
        powers = [(a*c//SCALE, ceil_ratio(b*d, SCALE))
                  for (a, b), (c, d) in zip(powers, steps)]
    return grid


def mean(node, n, m, upper):
    d0, b0, d1, b1 = node
    k = int(upper)
    top = SCALE*((m-n)*b0[k]+n*b1[k])
    bottom = (m-n)*d0[1-k]+n*d1[1-k]
    return ceil_ratio(top, bottom) if upper else top//bottom


def integral(grid, label):
    total_lo, total_hi = 0, 0
    if label in ("sphere", "q_min", "q_max"):
        n = {"sphere": 1, "q_min": 0, "q_max": 3}[label]
        q_cells = [(n, n, 3)]
    elif label == "rank_one":
        q_cells = [(j*j, (j+1)**2, NZ*NZ) for j in range(NZ)]
    else:
        require(label == "rank_two", "angular case")
        q_cells = [(NZ*NZ-(j+1)**2, NZ*NZ-j*j, 2*NZ*NZ) for j in range(NZ)]
    for k in range(NR):
        for low, high, den in q_cells:
            # W decreases in both s and q. Bound sqrt(u) and the positive
            # part of 1-u*(1+10W) separately on the radial-angular cell.
            upper = mean(grid[k], low, den, True)
            lower = mean(grid[k+1], high, den, False)
            a = max(0, SCALE-ceil_ratio((k+1)*(SCALE+10*upper), NR))
            b = max(0, SCALE-k*(SCALE+10*lower)//NR)
            require(0 <= a <= b, "positive cell bounds")
            total_lo += isqrt(k*a**3//(NR*SCALE))
            total_hi += isqrt((k+1)*b**3//(NR*SCALE))+1
    p, q = pi_bounds()
    scale = NR*len(q_cells)*SCALE
    return Q(16*total_lo, scale)/q, Q(16*total_hi, scale)/p


def decimal_bound(x, upper=False, digits=9):
    den = 10**digits
    k = -(-x*den // 1) if upper else x*den // 1
    s = "-" if k < 0 else ""
    return f"{s}{abs(k)//den}.{abs(k)%den:0{digits}d}"


def main():
    jumps, weights, num = inputs()
    require(weights[1][0][0] > weights[0][3][1], "positive denominator slope")
    grid = grid_data(jumps, weights)
    names = ["q_min", "rank_one", "rank_two", "sphere", "q_max"]
    data = [integral(grid, case) for case in names]
    require(all(x[1] < y[0] for x, y in zip(data, data[1:])), "distinct intervals")
    labels = ["numerator_slope_s0"]+names
    rows = [(key, decimal_bound(a), decimal_bound(b, True))
            for key, (a, b) in zip(labels, [num]+data)]
    target = Path(__file__).resolve().parent
    with (target/"rydberg.csv").open("w", encoding="utf-8", newline="") as out:
        w = writer(out, lineterminator="\n")
        w.writerow(["case", "lower", "upper"])
        w.writerows(rows)
    lines = [
        "Rydberg counting for five-electron atoms",
        "Exact rational and integer enclosures at tau=1/20",
        f"Uniform grid in u and the absolute polar cosine: {NR} by {NZ}",
        "PASS  six ordered groups and both signs for monotonicity in q",
        "PASS  Taylor step, product and integral enclosures",
        "PASS  three disjoint physical intervals and two auxiliary bounds",
    ]
    lines += [f"{k:20s} [{a}, {b}]" for k, a, b in rows]
    lines += ["q_min and q_max use fixed q = 0 and 1 as pointwise bounds.",
              "No error for actual finite-Z counts is inferred."]
    report = "\n".join(lines)+"\n"
    (target/"rydberg.log").write_text(report, encoding="utf-8", newline="\n")
    print(report, end="")


if __name__ == "__main__":
    main()
