"""Finite checks for Ionization thresholds and the hydrogenic limit.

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

    atom = basis(3)
    cols = [pair(i) | (1 << 8) for i in (1, 2, 3)]
    block = pair_block(columns(atom, cols), atom, cols)
    require(block == (Q(1960489, 839808), Q(1795057, 699840), u, v),
            "atomic paired block")
    return (x, y, u, v), block, e


def verify_removals():
    # The unnormalised ground vectors have coefficients (1,-t4,-t4,-t4)
    # and (1,-t5,-t5). We work separately on the constant and -t5 parts.
    # No radial or angular factors are included in these contractions.
    parent = [pair(i) | (1 << 8) for i in (1, 2, 3)]
    ion = basis(2)
    norms = {}
    for mode in range(10):
        out = {r: [0, 0] for r in ion}
        for j, c in enumerate(parent):
            r, sign = act(c, [(mode, False)])
            if sign and r in out:
                out[r][int(j > 0)] += sign
        # Matrix of the two ionic coefficients (constant and -t4)
        # against the two parent coefficients.
        proj = [out[pair(1)], [sum(out[pair(i)][a] for i in (2, 3, 4))
                              for a in range(2)]]
        target = [[1, 0], [0, 2]] if mode == 8 else [[0, 0], [0, 0]]
        require(proj == target, "axial ground contraction")
        # Triplet projection is the symmetric part of the two spin amplitudes.
        # As i = 1 always precedes the three p orbitals, ordering is fixed.
        trip = Q(0)
        for j in (2, 3, 4):
            for a, b in product(range(2), repeat=2):
                z = out[singles(1, j, a, b)]
                w = out[singles(1, j, b, a)]
                require(z[1]+w[1] == 0, "no triplet from p-p admixture")
                trip += Q(z[0]+w[0], 2)**2
        norms[mode] = trip
    require({k: v for k, v in norms.items() if v} == {2: Q(1, 2), 3: Q(1)},
            "2s annihilation spin projections")
    require(sum(norms.values()) == Q(3, 2), "equatorial removal norm")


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
    # The spin factor is computed by verify_removals.
    numerator = [Q(3, 2)*(1+3*t*t) for t in t4]
    denominator = [(1+2*t4[i]*t5[i])**2 for i in (0, 1)]
    cb = (numerator[0]/denominator[1], numerator[1]/denominator[0])
    amp = (cb[0]/d[1]**2, cb[1]/d[0]**2)
    require(Q("0.1297392870") < d[0] < d[1] < Q("0.1297392871"), "d")
    require(Q("88.22327296") < amp[0] < amp[1] < Q("88.22327297"), "C_B/d^2")
    return {"e_g": eg, "e_e": (e, e), "e_e_next": (e+Q(15, 256),)*2,
            "e5": e5, "abs_c4_over_sqrt3": t4, "abs_c5_over_sqrt2": t5,
            "d": d, "1/d": (1/d[1], 1/d[0]), "C_B": cb, "C_B/d^2": amp}


def profiles():
    gauss, shape = 0, 0
    coeff = [Q(0), Q(1, 4), Q(1)]
    points = [Q(-3, 5), Q(0), Q(4, 3)]
    for c, a, b, x, y in product(coeff, coeff, coeff, points, points):
        q = a*x*x+b*y*y
        p = c+q
        if not p:
            continue
        # Half-Laplacian of sqrt(P), divided by sqrt(P).
        lap = ((a+b)/p-((a*x)**2+(b*y)**2)/p**2)/2
        if a*b:
            w = ((a+b)*c+a*b*(x*x+y*y))/(2*p**2)
            require(lap == w >= 0, "two transverse coordinates")
        else:
            for kappa in [Q(0), Q(1, 2), Q(9, 10)]:
                speed2 = kappa**2*c*(a+b)/p**2
                w = (1-kappa**2)*c*(a+b)/(2*p**2)
                require(lap-speed2/2 == w >= 0, "one transverse coordinate")
        shape += 1
        for z, k, degree, t in product(points, [Q(1, 2), Q(7, 13)],
                                        [3, 5], [Q(1), Q(13, 4)]):
            # Divide all terms of the formal adjoint calculation by G.
            dt = -degree/(2*t)+(x*x+y*y+z*z)/(4*t*t)-k*k
            grad = [-x/(2*t), -y/(2*t), -z/(2*t)-k]
            delta = sum(s*s for s in grad)-3/(2*t)
            adj = p*(delta+2*k*grad[2])+2*a*x*grad[0]+2*b*y*grad[1]
            require(p*dt-adj == (q+(3-degree)*p/2)/t, "Gaussian adjoint")
            gauss += 1
    return gauss, shape


def decimal_bound(x, upper=False, digits=16):
    den = 10**digits
    k = -(-x*den // 1) if upper else x*den // 1
    s = "-" if k < 0 else ""
    return f"{s}{abs(k)//den}.{abs(k)%den:0{digits}d}"


def main():
    ion, atom, e = verify_spectra()
    verify_removals()
    data = constants(ion, atom, e)
    gauss, shape = profiles()
    root_dir = Path(__file__).resolve().parent
    rows = [(name, decimal_bound(a), decimal_bound(b, True))
            for name, (a, b) in data.items()]
    with (root_dir / "essential.csv").open("w", encoding="utf-8", newline="") as f:
        w = writer(f, lineterminator="\n")
        w.writerow(["quantity", "lower", "upper"])
        w.writerows(rows)
    results = [
        "Ionization thresholds and the hydrogenic limit",
        "Exact rational determinant and profile checks",
        "PASS  28 x 28 ionic matrix, all columns",
        "PASS  unique lowest line, first excited dimension 9, next gap 15/256",
        "PASS  56 x 3 atomic columns including couplings to other configurations",
        "PASS  ground-line contraction 1 + 2*t4*t5, t4=|c4|/sqrt(3), t5=|c5|/sqrt(2)",
        "PASS  triplet removal weights 1/2 and 1, all other modes zero",
        f"PASS  {gauss} Gaussian adjoint samples and {shape} profile samples",
        "Outward-rounded rational enclosures"
    ]
    results += [f"{name:23s} [{lo}, {hi}]" for name, lo, hi in rows]
    results += ["No many-electron asymptotic estimate is inferred from finite tests."]
    report = "\n".join(results)+"\n"
    (root_dir / "essential.log").write_text(report, encoding="utf-8", newline="\n")
    print(report, end="")


if __name__ == "__main__":
    main()
