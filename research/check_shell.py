"""Rational enclosures for the radial defect in Shell-Exchange.tex.

All certificate decisions use Python integers or fractions. The proof
uses the analytic bounds in the note as well as the finite checks here.
"""
from fractions import Fraction as F
from math import comb, factorial, lcm

from check_linear import decimal_bounds, pi_interval, require, root_bounds


# The rectangle is 0 <= u <= 8 and 0 <= v <= 64.
A, B = 52, 128
BITS = 160
S = 1 << BITS
EPS = F(1, 10**18)
ERR = F(1, 10**11)
CPI = pi_interval()


def zeta_scaled(p):
    """An approximation to S*zeta(p), within 3*(BITS+2) integer units."""
    require(p >= 3 and p % 2 == 1, "odd zeta input")
    d = [S//(j**p) for j in range(1, BITS+1)]
    accum = 0
    for i in range(1, BITS+1):
        accum += d[0] >> i
        d = [a-b for a, b in zip(d, d[1:])]
    return (accum << (p-1))//((1 << (p-1))-1)


def normalized_q(n):
    """Coefficients of (j+1)! a_j in increasing powers of 1/n²."""
    out = [[1], [2]]
    for j in range(1, n):
        v = [2*z for z in out[-1]]
        if len(v) < len(out[-2])+1:
            v.append(0)
        for k, z in enumerate(out[-2], 1):
            v[k] += j*(j+1)*z
        out.append(v)
    require(all(sum(row) == factorial(j+1) for j, row in enumerate(out)),
            "unit normalization")
    return out


def coefficients():
    """Use a Hankel product of the polynomial coefficients and odd zeta values."""
    N = A+B
    q = normalized_q(N)
    z = [zeta_scaled(3+2*j) for j in range(N//2+1)]
    fac = [factorial(j) for j in range(N+2)]
    previous = None
    P = []
    for i in range(A+1):
        row = q[i]
        left = [sum(x*y for x, y in zip(row, z[k:]))
                for k in range((N-i)//2+1)]
        H = [sum(x*y for x, y in zip(left, q[j]))//(fac[i+1]*fac[j+1])
             for j in range(N-i+1)]
        if i == 0:
            C = H
        else:
            C = [2*x-y for x, y in zip(previous, C[1:])]
        previous = H
        require(len(C) == N-i+1, "coefficient recurrence")
        P.append([((-4)**i*(-32)**j*C[j])//(fac[i]*fac[j])
                  for j in range(B+1)])
    return P


def remainder():
    """Check uniform bounds for P and both first derivatives."""
    def tail(x, n):
        require(n > x+1, "geometric series ratio")
        return F(x**n, factorial(n))/(1-F(x, n+1))

    # e < 11/4. Shift the two indices down once to majorize derivatives.
    e = F(11, 4)
    truncation = 2*(e**32*tail(4, A)+e**4*tail(32, B))
    zerr = 3*(BITS+2)+1
    rounding = F((1+2*A)*zerr, S)*e**36
    rounding += F((A+1)*(B+1)*(A+B+1), S)
    require(truncation+rounding <= EPS, "kernel and its derivatives")
    require(4*64**3*EPS < ERR/2, "diagonal and integral errors")


def square(P):
    """Exact bivariate square in the scaled coordinates u/8, v/64."""
    out = [[0]*(2*B+1) for _ in range(2*A+1)]
    for i, row in enumerate(P):
        for k in range(i+1):
            dest = out[i+k]
            other = P[k]
            for j, x in enumerate(row):
                if not x:
                    continue
                mult = x if i == k else 2*x
                for s, y in enumerate(other, j):
                    dest[s] += mult*y
    return out


def polynomials():
    """Exact coefficients on x=R/8 of q, the near exchange and near column mass."""
    remainder()
    P = coefficients()
    Q = square(P)
    N = 2*(A+B)+4
    D = lcm(*range(1, 2*B+4))
    denom = 2*S*S*D**2*8**(2*B+3)
    q = [0]*N
    J = [0]*N
    M = [0]*N
    for i, row in enumerate(P):
        for j, v in enumerate(row):
            q[i+j] += v*(denom//(S*8**j))
    # Each monomial is integrated on 0<=u<=R, R<=v<=64 and divided by R.
    # Coefficients are accumulated after multiplication by 2*S²*D²*8^(2B+3).
    for i, row in enumerate(Q):
        for j, value in enumerate(row):
            if not value:
                continue
            def moment(out, a, b, r, factor):
                val = (factor * value * 8**(a+r) * 64**(b+1)
                       * (D//(i+a+1)) * (D//(j+b+1)))
                out[i+a+r] += val << (3*(2*B+3))
                out[i+a+r+j+b+1] -= val << (3*(2*B+3-j-b-1))
            # J integrates (u+v-R); M integrates (v-u)(u+v-R)/2.
            moment(J, 1, 0, 0, 2)
            moment(J, 0, 1, 0, 2)
            moment(J, 0, 0, 1, -2)
            moment(M, 0, 2, 0, 1)
            moment(M, 2, 0, 0, -1)
            moment(M, 0, 1, 1, -1)
            moment(M, 1, 0, 1, 1)
    return (q, J, M), denom


def at(P, denom, r):
    """Evaluate at a rational nuclear radius r."""
    x = F(r, 4)
    def horner(poly):
        y = 0
        for a in reversed(poly):
            y = y*x+a
        return y/denom
    q, J, M = map(horner, P)
    p, pp = CPI
    lo = J-ERR
    hi = J+ERR+2*(q-M+2*ERR)/(64-2*r)
    require(0 < lo < hi and q > ERR, "exchange and diagonal")
    lx = root_bounds(F(81, 4)*(q+ERR)**4/p**5, 3)[1]
    ln = root_bounds(F(81, 4)*(q-ERR)**4/pp**5, 3)[0]
    return lo/pp-lx, hi/p-ln


DEG = 96
PREC = 2**120
MAX_DEPTH = 18
SLOPE = F(1, 10**6)


def bernstein(P, den):
    """Enclose values and first derivatives using Bernstein control points."""
    fac = factorial(DEG)
    out = []
    for poly in P:
        discarded = sum((1+j)*abs(x) for j, x in enumerate(poly) if j > DEG)
        require(F(discarded, den) < ERR/10, "effective polynomial degree")
        row = [poly[j]*(fac//comb(DEG, j)) for j in range(DEG+1)]
        out.append([sum(row[j]*comb(k, j) for j in range(k+1))*PREC//(den*fac)
                    for k in range(DEG+1)])
    margin = F((1+DEG*MAX_DEPTH)*2*DEG*2**MAX_DEPTH, PREC)
    require(margin < ERR/10, "dyadic subdivision and slopes")
    return out


def split(block):
    left, right = [], []
    for data in block:
        a, b = [], []
        while data:
            a.append(data[0])
            b.append(data[-1])
            data = [(x+y)//2 for x, y in zip(data, data[1:])]
        left.append(a)
        right.append(b[::-1])
    return left, right


def interval(data):
    return F(min(data), PREC)-ERR, F(max(data), PREC)+ERR


def check_sign(block, Rlo, Rhi, target):
    """P/N certify the two signs. I/D certify increasing/decreasing."""
    (q, Q), (j, J), (m, M) = map(interval, block)
    if q <= 0:
        return False
    p, pp = CPI
    if target == "P":
        return 4*p*p*j**3 > 81*Q**4
    tail = Q-m
    require(tail >= 0, "tail column norm upper bound")
    gap = 64-Rhi
    if target == "N":
        return 4*pp*pp*(J+2*tail/gap)**3 < 81*q**4
    require(Rlo > 0 and gap > 0, "tail derivative interval")

    def slope(data):
        steps = [b-a for a, b in zip(data, data[1:])]
        unit = DEG/(PREC*(Rhi-Rlo))
        return min(steps)*unit-ERR, max(steps)*unit+ERR

    (dq, dQ), (dj, dJ), (dm, dM) = map(slope, block)
    if dQ >= 0:
        return False
    if target == "I":
        # The derivative of pi times LDA is negative. Compare by cubing.
        lower = dj-2*tail/(Rlo*gap)-2*tail/gap**2
        return (SLOPE-lower)**3 * pp**2 < 48*q*(-dQ)**3
    require(target == "D", "sign or monotonicity test")
    upper = dJ+2*((1+Rhi/gap)*tail/Rlo+max(0, dQ-dm))/gap
    return (-SLOPE-upper)**3 * p**2 > 48*Q*(-dq)**3


def lda(q):
    """Enclose pi times LDA as a convex function of q=pi*K_single(x,x)."""
    p, pp = CPI
    return (root_bounds(F(81, 4)*q**4/pp**2, 3)[0],
            root_bounds(F(81, 4)*q**4/p**2, 3)[1])


def signed_mass(block, Rlo, Rhi):
    """Enclose half the integral of R² pi*d(R/2), including the tail."""
    length = Rhi-Rlo
    x = Rlo*2**MAX_DEPTH
    h = length*2**MAX_DEPTH
    require(x.denominator == h.denominator == 1, "dyadic endpoints")
    x, h = int(x), int(h)
    # Weighted averages of the three polynomials via Bernstein moments.
    integers = [x*x*(DEG+2)*(DEG+3) + 2*x*h*(j+1)*(DEG+3)
                + h*h*(j+1)*(j+2) for j in range(DEG+1)]
    norm = sum(integers)*PREC
    mean, J, M = [F(sum(c*v for c, v in zip(row, integers)), norm) for row in block]
    q, Q = interval(block[0])
    require(0 < q < Q and q <= mean-ERR <= mean+ERR <= Q, "mean range")
    # Jensen below and chord above for q^(4/3). The weighted mean tail
    # is nonnegative and its denominator is at least 64-Rhi.
    g, G = lda(q)[1], lda(Q)[1]
    upper_lda = (g*(Q-mean-ERR)+G*(mean+ERR-q))/(Q-q)
    lower_lda = lda(mean-ERR)[0]
    mass = (Rhi**3-Rlo**3)/6
    lower = mass*(J-ERR-upper_lda)
    upper = mass*(J+ERR+2*(mean-M+2*ERR)/(64-Rhi)-lower_lda)
    require(lower <= upper, "mass enclosure")
    scale = 10**16
    return F((lower*scale)//1, scale), -F((-upper*scale)//1, scale)


def certified_cover(P, den):
    # Endpoints are nuclear radii in units 1/32. Use x=r/4 in [0,1].
    runs = [(0, 17, "N"), (17, 18, "I"), (18, 81, "P"),
            (81, 85, "D"), (85, 100, "N"), (100, 106, "I"),
            (106, 128, "P")]
    counts = [0]*len(runs)
    per_run = [[F(0), F(0)] for _ in runs]
    targets = (27, 29, 32, 128)
    cumulative = {target: [F(0), F(0)] for target in targets}
    deepest = 0

    def visit(block, a, b, depth):
        nonlocal deepest
        for k, (first, last, target) in enumerate(runs):
            if first <= a and b <= last:
                if depth >= 8 and check_sign(block, a/16, b/16, target):
                    mass = signed_mass(block, a/16, b/16)
                    for j in range(2):
                        per_run[k][j] += mass[j]
                        for cut in targets:
                            if b <= cut:
                                cumulative[cut][j] += mass[j]
                    counts[k] += 1
                    deepest = max(deepest, depth)
                    return
                break
        require(depth < MAX_DEPTH, f"interval still open at {a/32}, {b/32}")
        left, right = split(block)
        mid = (a+b)/2
        visit(left, a, mid, depth+1)
        visit(right, mid, b, depth+1)

    visit(bernstein(P, den), F(0), F(128), 0)
    print(f"Certified 7 intervals by {sum(counts)} dyadic blocks, depth {deepest}")
    require(counts == [62, 2, 189, 8, 197, 12, 112] and deepest == 12,
            "deterministic cover")
    print("Block counts", counts)
    for i, value in enumerate(per_run):
        print("Run", i, decimal_bounds(value, 8))
    for i in targets:
        print("Cumulative", i, decimal_bounds(cumulative[i], 8))
    require(cumulative[27][1] < F(-1, 1000) and
            cumulative[29][0] > F(9, 10000) and
            cumulative[32][0] > F(45, 10000), "cumulative crossing")
    require(F(417, 10000) < cumulative[128][0] <=
            cumulative[128][1] < F(435, 10000), "mass in the core")
    def transition(k):
        # The signed value is monotone on this interval. Use its smaller endpoint.
        i, j, direction = runs[k]
        r = F(i if direction == "I" else j, 32)
        lo = at(P, den, r)[0]
        require(lo < 0, "transition endpoint")
        return -lo*4*CPI[1]*(F(j, 32)**3-F(i, 32)**3)/3
    first = -per_run[0][1], -per_run[0][0]+transition(1)
    second = -per_run[4][1], -per_run[4][0]+transition(3)+transition(5)
    print("Negative masses", decimal_bounds(first), decimal_bounds(second))
    require(F(616, 100000) < first[0] <= first[1] < F(623, 100000),
            "first negative mass")
    require(F(36, 100000) < second[0] <= second[1] < F(103, 100000),
            "second negative mass")
    require(first[0]+second[0] > F(653, 100000), "two negative masses")
    require(second[1] < cumulative[32][0], "no later cumulative zero up to r=4")


def main():
    polys, den = polynomials()
    for r, sign in [(F(1, 2), -1), (1, 1), (2, 1), (3, -1), (4, 1)]:
        d = at(polys, den, r)
        require(min(sign*v for v in d) > 0, "sample sign")
        print(r, decimal_bounds(d, 10), flush=True)
    certified_cover(polys, den)


if __name__ == "__main__":
    main()
