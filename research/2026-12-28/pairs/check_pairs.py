"""Exact finite checks for the successive pair density of five-electron atoms.

Python 3.10+, standard library. The determinant code uses all ten spin modes
and retains the core in every basis vector. The table and bounds use no
floating point arithmetic.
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


def L(i):
    return 2*J[0][i]-K[0][i]


def pair_diag(i, m):
    return J[0][0]+L(i)+2*L(m)+J[m][m]+2*J[i][m]-K[i][m]


A, B, C, U, V = pair_diag(2, 1), pair_diag(2, 3), pair_diag(1, 2), K[2][1], K[2][3]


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


BASIS = [3+sum(1 << s for s in state) for state in combinations(range(2, 10), 3)]
POS = {mask: i for i, mask in enumerate(BASIS)}


def zero(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def add(matrix, steps, factor):
    for col, mask in enumerate(BASIS):
        new, sign = act(mask, steps)
        if sign and new in POS:
            matrix[POS[new]][col] += sign*factor


def coulomb():
    result = zero(56)
    for i, j, k, l in product(range(5), repeat=4):
        # The projection fixes core number, and each p index must occur
        # evenly by reflection. All surviving patterns have paired labels.
        if i == j and k == l:
            value = J[i][k]
        elif (i == k and j == l) or (i == l and j == k):
            value = K[i][j]
        else:
            continue
        for alpha, beta in product(range(2), repeat=2):
            steps = [(2*j+alpha, False), (2*l+beta, False),
                     (2*k+beta, True), (2*i+alpha, True)]
            add(result, steps, value/2)
    return result


def one_body(i, j):
    result = zero(56)
    for l, k in [(i, j), (j, i)]:
        for alpha in range(2):
            add(result, [(2*k+alpha, False), (2*l+alpha, True)], Q(1))
    return result


def spin_mode(i, m, alpha):
    return POS[3+(3 << (2*m))+(1 << (2*i+alpha))]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def characteristic(a):
    # det(t I - a) in descending powers via Faddeev-LeVerrier.
    n = len(a)
    b = [[Q(i == j) for j in range(n)] for i in range(n)]
    coeff = [Q(1)]
    for k in range(1, n+1):
        b = mul(a, b)
        x = -sum(b[i][i] for i in range(n))/k
        coeff.append(x)
        for i in range(n):
            b[i][i] += x
    require(b == zero(n), "Cayley-Hamilton")
    return coeff


def polynomial(roots):
    coeff = [Q(1)]
    for x in roots:
        coeff = [a-x*b for a, b in zip(coeff+[0], [0]+coeff)]
    return coeff


def parity(mask):
    return tuple(i for i in range(2, 5) if ((mask >> (2*i)) & 3).bit_count() == 1)


def verify_matrix():
    h = coulomb()
    for i, j in product(range(56), repeat=2):
        require(h[i][j] == h[j][i], "Hamiltonian symmetry")
        if parity(BASIS[i]) != parity(BASIS[j]):
            require(h[i][j] == 0, "reflection block")
    active = range(1, 5)
    pair_count = 0
    for i in active:
        for m, n, alpha, beta in product(active, active, range(2), range(2)):
            if m == i or n == i:
                continue
            value = pair_diag(i, m) if m == n else K[m][n]
            p, q = spin_mode(i, m, alpha), spin_mode(i, n, beta)
            require(h[p][q] == (alpha == beta)*value, "pair block entry")
            pair_count += 1
    cross_count = 0
    for i, j in combinations(active, 2):
        t = one_body(i, j)
        for m, n, alpha, beta in product(active, active, range(2), range(2)):
            if m == i or n == j:
                continue
            value = int(m == n) - int(m == j and n == i)
            p, q = spin_mode(i, m, alpha), spin_mode(j, n, beta)
            require(t[p][q] == (alpha == beta)*value, "off-diagonal transition")
            cross_count += 1
    extras = []
    for modes in combinations(active, 3):
        idx = [k for k, mask in enumerate(BASIS)
               if all(((mask >> (2*i)) & 3).bit_count() == 1 for i in modes)]
        require(len(idx) == 8, "three singles")
        block = [[h[i][j] for j in idx] for i in idx]
        pairs = list(combinations(modes, 2))
        t = J[0][0]+sum(L(i) for i in modes)+sum(J[i][j] for i, j in pairs)
        split = U-V if 1 in modes else Q(0)
        quartet = t-sum(K[i][j] for i, j in pairs)
        roots = [quartet]*4 + [t+split]*2 + [t-split]*2
        require(characteristic(block) == polynomial(roots), "three singles spectrum")
        extras.extend(roots)
    return extras, pair_count, cross_count


def sqrt_bracket(x):
    require(x >= 0, "nonnegative radicand")
    scale = 10**26
    y = isqrt(x.numerator*scale**2//x.denominator)
    return Q(y, scale), Q(y+1, scale)


def decimal_bound(x, upper=False, digits=14):
    den = 10**digits
    k = -(-x*den // 1) if upper else x*den // 1
    s = "-" if k < 0 else ""
    return f"{s}{abs(k)//den}.{abs(k)%den:0{digits}d}"


def main():
    extras, pair_count, cross_count = verify_matrix()
    require([A, B, C, U, V] ==
            [Q(1960489, 839808), Q(1795057, 699840), Q(5144837, 2099520),
             Q(15, 512), Q(27, 2560)], "rational parameters")
    radicand = (B+V-A)**2+8*U*U
    require((A+B+V)/2 == Q(16493659, 6718464), "ground energy trace")
    require(radicand/4 == Q(733174301809, 6718464**2), "ground discriminant")
    r0, r1 = sqrt_bracket(radicand)
    e0, e1 = (A+B+V-r1)/2, (A+B+V-r0)/2
    g0, g1 = (1-(B+V-A)/r0)/2, (1-(B+V-A)/r1)/2
    e_next = min(extras+[B-V, C-V])
    require(e_next == Q(2006759, 839808) < (A+B+V+r0)/2, "first excited value")
    d0, d1 = e_next-e1, e_next-e0
    h3 = min(extras[-8:]+[B-V])
    require(h3 == Q(706213, 279936), "three p modes lower bound")
    require(min(extras[:-8]+[C-V]) == e_next, "one 2s mode lower bound")
    require(h3-A > 2*(e_next-A-U) > 0, "linear population bound")
    lower = (A-e1+2*g0*(e_next-A-U), A-e0+2*g1*(e_next-A-U))
    upper = (A-e1+2*g0*(e_next-A), A-e0+2*g1*(e_next-A))
    require(Q("0.00832388008") < lower[0] < upper[1] < Q("0.00991518898"),
            "Slater mixture penalty")
    require(0 < g0 < g1 < Q(1, 2) and g0*d0 > Q("0.0016"), "Slater margin")

    def nu(e, bit):
        return (sqrt_bracket((2*(C-e)+V)**2-8*V*V)[bit]-V)/2

    t0, t1 = nu(e1, 0), nu(e0, 1)
    require(Q("0.12") < t0 <= t1 < Q("0.13"), "positive tilt root")
    z = Q("0.13")
    require(min(A+z-e1-2*U, B-z-e1-U-V, B+z-e1-U-V) > Q("0.06"),
            "positive singleton block margin")
    ratio_max = V/(C+t0+V-e1)
    require(ratio_max < Q(1, 20) and g1 < Q(1, 32), "crossing coefficient")
    require(J[2][2]-J[2][3] == 2*V, "direct anisotropy")

    def direct_bounds(purity):
        # Interval formulas for the total p population and sum of squares.
        def at(a, b):
            x, y, z = Q(2), 2*(1-b), 1+2*a
            w = 3*a*a+2*a*(1-b)+(1-b)**2*purity
            return ((x*x*J[0][0]+y*y*J[1][1]+z*z*J[2][3])/2+
                    x*y*J[0][1]+x*z*J[0][2]+y*z*J[1][2]+V*w)

        return at(g0, g1), at(g1, g0)

    mean_l, mean_u = direct_bounds(Q(1, 3))
    pure_l, pure_u = direct_bounds(Q(1))
    bounds = [
        ("ground_repulsion", e0, e1),
        ("population_gamma", g0, g1),
        ("hydrogen_CI_gap", d0, d1),
        ("Slater_overlap_gap", d0*g0, d1*g1),
        ("Slater_gap_lower_coefficient", *lower),
        ("Slater_gap_upper_coefficient", *upper),
        ("endpoint_tilt", t0, t1),
        ("exchange_mean", e0-mean_u, e1-mean_l),
        ("exchange_rank_one", e0-pure_u, e1-pure_l),
        ("exchange_purity_slope", -V*(1-g0)**2, -V*(1-g1)**2)
    ]
    lines = ["All exact checks passed",
             "10 spin modes, closed 1s pair, 56 determinants",
             f"Paired-block matrix entries = {pair_count}",
             f"Spin-resolved transition entries = {cross_count}",
             "Four exact degree-eight characteristic polynomials checked"]
    for name, lo, hi in bounds:
        require(lo <= hi and hi-lo < Q(1, 10**20), "interval width")
        lines.append(f"{name} in ({decimal_bound(lo)}, {decimal_bound(hi, True)})")
    labels = ["1s", "2s", "2p1", "2p2", "2p3"]
    with Path("pairs.csv").open("w", encoding="utf-8", newline="") as f:
        table = writer(f, lineterminator="\n")
        table.writerow(["orbital_i", "orbital_j", "J_ij", "K_ij"])
        for i in range(5):
            for j in range(i, 5):
                table.writerow([labels[i], labels[j], J[i][j], K[i][j]])
    data = "\n".join(lines)+"\n"
    Path("pairs.log").write_bytes(data.encode("utf-8"))
    print(data, end="")


if __name__ == "__main__":
    main()
