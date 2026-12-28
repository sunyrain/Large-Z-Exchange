"""Finite checks for Two ionic channels at the equator.

Python 3.10+ standard library only. Coordinates, radial normalisations,
determinant signs and the arithmetic for the radical enclosures are explicit.
The analytic estimates for the physical wavefunctions are not simulated.
"""

from csv import writer
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, factorial, isqrt
from pathlib import Path


def require(flag, label):
    if not flag:
        raise ArithmeticError(label)


# 1s, 2s, 2p_1, 2p_2, 2p_3. Radial factors include the normalization of
# r^2 dr. Angular functions are normalized in probability measure.
POLY = [[1], [2, -1], [0, 1], [0, 1], [0, 1]]
NORM = [Q(4), Q(1, 8), Q(1, 24), Q(1, 24), Q(1, 24)]


def triangle(k, l, alpha, beta):
    # Integral of r^k s^l exp(-alpha*r-beta*s) on 0<s<r.
    require(k >= 0 and l >= 0, "radial exponents")
    return sum(Q(comb(k, i)*factorial(k-i)*factorial(i+l))
               / alpha**(k-i+1) / (alpha+beta)**(i+l+1)
               for i in range(k+1))


def radial_product(i, j):
    p, q = POLY[i], POLY[j]
    coeff = [sum(c*d for r, c in enumerate(p) for s, d in enumerate(q)
                 if r+s == l) for l in range(len(p)+len(q)-1)]
    return coeff, Q(2+(i == 0)+(j == 0), 2)


def radial(p, q, k):
    a, b = p[1], q[1]
    return sum(c*d*(triangle(1+i-k, 2+j+k, a, b)
                    + triangle(1+j-k, 2+i+k, b, a))
               for i, c in enumerate(p[0]) for j, d in enumerate(q[0])
               if c*d)


def direct(i, j):
    x, y = radial_product(i, i), radial_product(j, j)
    value = radial(x, y, 0)
    if min(i, j) >= 2:
        value += Q(4 if i == j else -2, 25)*radial(x, y, 2)
    return NORM[i]*NORM[j]*value


def exchange(i, j):
    x = radial_product(i, j)
    if i == j:
        return direct(i, j)
    if max(i, j) < 2:
        value = radial(x, x, 0)
    elif min(i, j) < 2:
        value = radial(x, x, 1)/3
    else:
        value = Q(3, 25)*radial(x, x, 2)
    return NORM[i]*NORM[j]*value


J = [[direct(i, j) for j in range(5)] for i in range(5)]
K = [[exchange(i, j) for j in range(5)] for i in range(5)]


# Creation and annihilation act on bit strings in ascending spin-mode order.
def act(mask, steps):
    sign = 1
    for index, create in steps:
        bit = 1 << index
        if bool(mask & bit) == create:
            return None, 0
        if (mask & (bit-1)).bit_count() % 2:
            sign = -sign
        mask ^= bit
    return mask, sign


def basis(k):
    return [3+sum(1 << j for j in state)
            for state in combinations(range(2, 10), k)]


def pair(i):
    return 3 | (3 << (2*i))


def singles(i, j, a, b):
    return 3 | (1 << (2*i+a)) | (1 << (2*j+b))


def columns(rows, cols):
    # All core occupations are fixed. Reflection and preservation of the
    # core occupation leave only paired patterns of the four spatial labels.
    h = {(r, c): Q(0) for r, c in product(rows, cols)}
    for i, j, k, l in product(range(5), repeat=4):
        if i == j and k == l:
            value = J[i][k]
        elif (i == k and j == l) or (i == l and j == k):
            value = K[i][j]
        else:
            continue
        for a, b in product(range(2), repeat=2):
            steps = [(2*j+a, False), (2*l+b, False),
                     (2*k+b, True), (2*i+a, True)]
            for c in cols:
                r, sign = act(c, steps)
                if sign and (r, c) in h:
                    h[r, c] += sign*value/2
    return h


def pair_block(h, rows, cols):
    # Also test invariance in the full shell before reading the diagonal.
    x, y, u, v = (h[cols[i], cols[j]] for i, j in
                 [(0, 0), (1, 1), (0, 1), (1, 2)])
    for r, c in product(rows, cols):
        if r not in cols:
            expected = Q(0)
        elif r == c:
            expected = x if c == cols[0] else y
        else:
            expected = u if cols[0] in (r, c) else v
        require(h[r, c] == expected, "paired block including signs")
    return x, y, u, v


def verify_spectra():
    ion = basis(2)
    require(len(ion) == 28, "ionic cluster size")
    h = columns(ion, ion)
    require(all(h[r, c] == h[c, r] for r, c in product(ion, repeat=2)),
            "ionic matrix symmetry")
    pairs = [pair(i) for i in range(1, 5)]
    x, y, u, v = pair_block(h, ion, pairs)
    require((x, y, u, v) == (Q(586373, 373248), Q(29523541, 16796160),
                              Q(15, 512), Q(27, 2560)), "ionic parameters")
    seen = set(pairs)
    levels = []
    for i, j in combinations(range(1, 5), 2):
        mean = Q(5554291, 3359232) if i == 1 else Q(29169247, 16796160)
        gap = u if i == 1 else v
        for a, b in product(range(2), repeat=2):
            c = singles(i, j, a, b)
            require(c not in seen, "distinct unpaired column")
            seen.add(c)
            for r in ion:
                expected = mean*int(r == c)-gap*int(r == singles(i, j, b, a))
                require(h[r, c] == expected, "triplet and singlet columns")
        levels += [mean-gap]*3+[mean+gap]
    require(seen == set(ion), "all ionic columns")
    levels += [y-v]*2
    # The two remaining roots are the symmetric pair levels, one below x,
    # the other above y+2*v. The upper root cannot precede the triplets.
    e = Q(1363969, 839808)
    require(len(levels) == 26 and x < e < e+2*u < y+2*v and u > 0,
            "separation from symmetric pair roots")
    require(min(levels) == e and levels.count(e) == 9,
            "first excited ionic term")
    require(min(t for t in levels if t != e) == e+Q(15, 256),
            "ionic margin after triplets")

    require(Q(29169247, 16796160)-v == Q(1449605, 839808), "3P slope")
    require(Q(29169247, 16796160)+v == y-v == Q(14673197, 8398080),
            "1D slope")
    require(x+y+2*v == Q(2813231, 839808), "1S trace")
    atom = basis(3)
    cols = [pair(i) | (1 << 8) for i in (1, 2, 3)]
    block = pair_block(columns(atom, cols), atom, cols)
    require(block == (Q(1960489, 839808), Q(1795057, 699840), u, v),
            "atomic paired block")
    return (x, y, u, v), block, e


def verify_dipole():
    # Exact radial integral for the real Cartesian 2p_z and 2s.
    integral = Q(2*factorial(4)-factorial(5), 24)
    require(integral == -3, "dipole radial integral")
    # Symbolically keep the b pair and minus t4 times the three p pairs.
    out = {r: [Q(0), Q(0)] for r in basis(2)}
    for i, a, spin in product((1, 2, 3, 4), (1, 4), (0, 1)):
        r, sign = act(pair(i), [(2*a+spin, False), (2*(5-a)+spin, True)])
        if sign:
            out[r][int(i > 1)] += integral*sign
    # Same sign for both pair contractions, opposite signs in the singlet.
    pos, neg = singles(1, 4, 0, 1), singles(1, 4, 1, 0)
    require({r: t for r, t in out.items() if any(t)} ==
            {pos: [-3, -3], neg: [3, 3]}, "ionic dipole singlet")
    require(16*sum(t[0]**2 for t in out.values()) == 288, "singlet factor")


def channel_test(orbital, t4, t5):
    ion = basis(2)
    parent = [(pair(i) | (1 << 8), Q(1) if i == 1 else -t5)
              for i in (1, 2, 3)]
    weights = [Q(0) for _ in range(6)]
    total = Q(0)
    for spin in (0, 1):
        # Project the removal of a general spatial combination onto the
        # 28-dimensional space, separately for both distinguished spins.
        z = {r: Q(0) for r in ion}
        for (c, amp), (j, coeff) in product(parent, enumerate(orbital, 1)):
            r, sign = act(c, [(2*j+spin, False)])
            if sign:
                z[r] += coeff*amp*sign
        total += sum(x*x for x in z.values())
        pp = [z[pair(i)] for i in (2, 3, 4)]
        centre, trace = z[pair(1)], sum(pp)
        weights[0] += (centre-t4*trace)**2/(1+3*t4**2)
        weights[5] += (3*t4*centre+trace)**2/(3*(1+3*t4**2))
        weights[4] += sum((x-trace/3)**2 for x in pp)
        for i, j in combinations(range(1, 5), 2):
            for a, b in product((0, 1), repeat=2):
                x, y = z[singles(i, j, a, b)], z[singles(i, j, b, a)]
                weights[1 if i == 1 else 3] += ((x+y)/2)**2
                weights[2 if i == 1 else 4] += ((x-y)/2)**2
    require(sum(weights) == total, "six orthogonal groups")
    s, x, y, z = orbital
    q, h = z*z, x*x+y*y
    expected = [(1+2*t4*t5)**2*q/(1+3*t4**2), Q(3, 2)*s*s, Q(1, 2)*s*s,
                Q(3, 2)*t5**2*h, t5**2*(h/2+2*q/3),
                (3*t4-2*t5)**2*q/(3*(1+3*t4**2))]
    require(weights == expected, "six angular intensities")


def verify_channels():
    # A homogeneous quadratic form in four orbital amplitudes is determined
    # by the four axes and six pairwise sums. After clearing 1+3*t4^2 the
    # coefficients have degree at most two in each of t4 and t5.
    shapes = [tuple(Q(i == j or i == k) for i in range(4))
              for j in range(4) for k in range(j, 4)]
    nodes = [Q(0), Q(1, 5), Q(2, 7)]
    for x, a, b in product(shapes, nodes, nodes):
        channel_test(x, a, b)
    return len(shapes)*len(nodes)**2


def root(block, m, a, b, rad):
    # Paired eigenvector (1,-t,...,-t), t=a+b*sqrt(rad).
    # m*u*t^2+(y+(m-1)*v-x)*t-u=0, E=x-m*u*t.
    x, y, u, v = block
    slope = y+(m-1)*v-x
    require(m*u*(a*a+b*b*rad)+slope*a-u == 0, "constant root equation")
    require(2*m*u*a*b+slope*b == 0, "radical root equation")
    scale = 10**35
    q = isqrt(rad*scale**2)
    require(q*q <= rad*scale**2 < (q+1)**2, "radical enclosure")
    t = a+b*Q(q, scale), a+b*Q(q+1, scale)
    require(0 < t[0] < t[1], "positive amplitude ratio")
    return t, (x-m*u*t[1], x-m*u*t[0]), (x-m*u*a, -m*u*b)


def constants(ion, atom, e):
    t4, eg, er = root(ion, 3, Q(-69821, 59049), Q(2, 59049), 1509308377)
    t5, e5, ar = root(atom, 2, Q(-809747, 393660), Q(1, 393660), 733174301809)
    require(er == (Q(2813231, 1679616), -Q(5, 1679616)), "ionic energy")
    require(ar == (Q(16493659, 6718464), -Q(1, 6718464)), "parent energy")
    d = (2*(e-eg[1]), 2*(e-eg[0]))
    # c4=-sqrt(3)*t4, c5=-sqrt(2)*t5.
    # The spin factor is computed by verify_channels.
    numerator = [Q(3, 2)*(1+3*t*t) for t in t4]
    denominator = [(1+2*t4[i]*t5[i])**2 for i in (0, 1)]
    cb = (numerator[0]/denominator[1], numerator[1]/denominator[0])
    ds = tuple(x+Q(15, 128) for x in d)
    cs = tuple(288*(1-t4[j])**2/((1+3*t4[j]**2)*ds[j]**4) for j in (1, 0))
    tail = (cs[0]*(d[0]/3)**8, cs[1]*(d[1]/3)**8)
    require(Q("55224.9550") < cs[0] < cs[1] < Q("55224.9551"),
            "algebraic coefficient")
    quotient = (cb[0]/tail[1], cb[1]/tail[0])
    scale = 10**18
    y = (Q(quotient[0]*scale//1, scale), Q(-(-quotient[1]*scale//1), scale))
    t = (log_positive(y[0])[0]/2, log_positive(y[1])[1]/2)
    require(Q("7.30148") < t[0] < t[1] < Q("7.301485"), "crossover shift")
    return {"e_g": eg, "e_e": (e, e), "e_s": (e+Q(15, 256),)*2,
            "t4": t4, "t5": t5, "d": d, "d_s": ds,
            "C_B": cb, "C_s": cs, "C_s*(d/3)^8": tail, "t_equal": t}


def log_positive(x):
    # Enclose log x for x>=1 by reducing to [1,2] and summing atanh.
    require(x >= 1, "positive log")
    k = 0
    while x > 2:
        x /= 2
        k += 1

    def series(y, n=31):
        z = (y-1)/(y+1)
        require(0 <= z <= Q(1, 3), "reduced log range")
        lower = sum(2*z**(2*i+1)/(2*i+1) for i in range(n))
        return lower, lower+2*z**(2*n+1)/((2*n+1)*(1-z*z))

    z, b = series(x), series(Q(2))
    return tuple(z[i]+k*b[i] for i in (0, 1))


def decimal_bound(x, upper=False, digits=16):
    den = 10**digits
    k = -(-x*den // 1) if upper else x*den // 1
    s = "-" if k < 0 else ""
    return f"{s}{abs(k)//den}.{abs(k)%den:0{digits}d}"


def main():
    ion, atom, e = verify_spectra()
    verify_dipole()
    n = verify_channels()
    data = constants(ion, atom, e)
    root_dir = Path(__file__).resolve().parent
    rows = [(name, decimal_bound(a), decimal_bound(b, True))
            for name, (a, b) in data.items()]
    with (root_dir / "channels.csv").open("w", encoding="utf-8", newline="") as f:
        w = writer(f, lineterminator="\n")
        w.writerow(["quantity", "lower", "upper"])
        w.writerows(rows)
    results = [
        "Two ionic channels at the equator",
        "Rational arithmetic with outward rounding",
        "PASS  28 x 28 ionic matrix, all six group slopes",
        "PASS  56 x 3 atomic columns, paired ground vector",
        "PASS  dipole spin singlet, relative signs, radial integral -3",
        f"PASS  six angular intensities at all {n} interpolation nodes",
        "PASS  algebraic coefficient and logarithmic crossover shift",
        "Certified numerical enclosures"
    ]
    results += [f"{name:15s} [{lo}, {hi}]" for name, lo, hi in rows]
    results += ["These finite checks do not replace the asymptotic analysis."]
    report = "\n".join(results)+"\n"
    (root_dir / "channels.log").write_text(report, encoding="utf-8", newline="\n")
    print(report, end="")


if __name__ == "__main__":
    main()
