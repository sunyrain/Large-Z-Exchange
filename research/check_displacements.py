"""Certify the signs of the three displacements in Nuclear-Correction.tex.

Exact integer and rational arithmetic. Analytic inputs include the shell
formula, Hankel isometry and the tail comparison of Shell-Exchange.tex.
"""
from fractions import Fraction as F
from math import comb, factorial, lcm

import check_shell as core
from check_linear import pi_interval, require, root_bounds


# Core rectangle uses the earlier normalization and certificate.
def kernel0():
    rows = [[core.S*(-8)**i*(-64)**j//
             (factorial(i)**2*factorial(j)**2*(i+j+1))
             for j in range(core.B+1)] for i in range(core.A+1)]
    return rows


def multiply(p, q):
    out = [[0]*(2*core.B+1) for _ in range(2*core.A+1)]
    for i, row in enumerate(p):
        for k, other in enumerate(q):
            target = out[i+k]
            for j, a in enumerate(row):
                if a:
                    for l, b in enumerate(other, j):
                        if b:
                            target[l] += a*b
    return out


def extra_core(q):
    """Integral of (u+v-R) on [0,R] x [R,64] and unweighted on [0,R] x [0,64].

    Both include the 1/R. The inputs here are products of scaled kernels.
    """
    d = lcm(*range(1, 2*core.B+4))
    den = 2*core.S**2*d**2*8**(2*core.B+3)
    j0 = [0]*(2*(core.A+core.B)+4)
    whole = [0]*len(j0)
    for i, row in enumerate(q):
        for j, value in enumerate(row):
            if not value:
                continue

            def moment(a, b, r, factor):
                val = (factor*value*8**(a+r)*64**(b+1)
                       *(d//(i+a+1))*(d//(j+b+1)))
                j0[i+a+r] += val << (3*(2*core.B+3))
                j0[i+a+r+j+b+1] -= val << (3*(2*core.B+3-j-b-1))
            moment(1, 0, 0, 2)
            moment(0, 1, 0, 2)
            moment(0, 0, 1, -2)
            whole[i] += value*128*(d//(i+1))*(d//(j+1)) << (3*(2*core.B+3))
    return j0, whole, den


def near():
    (q, j, m), den = core.polynomials()
    p, k = core.coefficients(), kernel0()
    h, _, d1 = extra_core(multiply(p, k))
    _, p0, d2 = extra_core(multiply(k, k))
    require(den == d1 == d2, "matching core denominators")
    diagonal = [0]*len(j)
    for i, row in enumerate(k):
        for l, value in enumerate(row):
            diagonal[i+l] += value*(den//(core.S*8**l))
    require(all(x % (i+1) == 0 for i, x in enumerate(diagonal)),
            "mean diagonal has integral numerator")
    remainder = [x//(i+1)-p0[i] for i, x in enumerate(diagonal)]
    return [[F(x, den) for x in y] for y in [q, j, m, diagonal, h, remainder]]


# Four exterior slabs, in u/8 and v/V. The lower boundary is V/2.
A = 40
BITS = 352
S = 1 << BITS
SLABS = ((128, 1, 232, 352), (256, 2, 236, 352), (512, 3, 304, 416),
         (1024, 5, 368, 480), (2048, 8, 448, 576), (4096, 13, 552, 736),
         (8192, 20, 712, 944))
PREC = 1 << 124


def alternating(k, m, weights):
    """Euler transform of the alternating shifted sum."""
    acc = 0
    top = S*m**(2*k)
    # Each n in the forward differences has coefficient of magnitude at most 1.
    for i, weight in enumerate(weights):
        acc += weight*(top//((m+i)**(3+2*k)))
    return acc >> BITS


def moment0(k, m, weights):
    """Approximate S*m^(2k) times the positive zeta tail from m."""
    a = alternating(k, m, weights)
    if m == 1:
        return (a << (2*k+2))//((1 << (2*k+2))-1)
    r = (m+1)//2
    half = moment0(k, r, weights)
    return (-a if m % 2 == 0 else a) + half*m**(2*k)//(4*(2*r)**(2*k))


def hydrogen(v, m, b):
    """Dyadic coefficients for shells n>=m on one exterior slab."""
    n = A+b
    w = []
    c = S
    for i in range(BITS):
        c -= comb(BITS, i)
        w.append((-1)**i*c)
    y0 = [moment0(k, m, w) for k in range(n//2+1)]
    # Y[j][k] approximates S*m^j sum n^-3 a_j(n^-2) (m/n)^(2k).
    y = [y0, [m*x for x in y0]]
    for j in range(1, n):
        y.append([(2*m*y[j][k]+j*y[j-1][k+1])//(j+2)
                  for k in range((n-j-1)//2+1)])
    q = core.normalized_q(A)
    p = []
    previous = None
    for i in range(A+1):
        weights = [c*m**(2*(i//2-k)) for k, c in enumerate(q[i])]
        den = factorial(i+1)*m**(2*(i//2))
        h = [sum(c*x for c, x in zip(weights, row))//den
             for row in y[:n-i+1]]
        coeff = h if i == 0 else [2*x-z//m for x, z in zip(previous, coeff[1:])]
        previous = h
        p.append([((-4)**i*(-v)**j*coeff[j])//
                  (factorial(i)*factorial(j)*(2*m)**j) for j in range(b+1)])
    return p


def bessel(v, b):
    return [[S*(-8)**i*(-v)**j//(factorial(i)**2*factorial(j)**2*(i+j+1))
             for j in range(b+1)] for i in range(A+1)]


def projected(p, b):
    """Contract the row polynomials with each monomial on [1/2,1]."""
    moments = [(S-(S >> (j+1)))//(j+1) if j+1 <= BITS
               else (S-1)//(j+1) for j in range(2*b+3)]
    return [[sum(x*y for x, y in zip(row, moments[k:])) for k in range(b+3)]
            for row in p]


def gram(proj, p, h):
    """Power coefficients of the v/V moment of degree h in a kernel product."""
    out = [0]*(2*A+1)
    for i, row in enumerate(proj):
        shifted = row[h:]
        for j, z in enumerate(p):
            out[i+j] += sum(a*b for a, b in zip(shifted, z))
    return out


def include(rows, v, m, b, bits):
    global BITS, S
    BITS, S = bits, 1 << bits
    p, k = hydrogen(v, m, b), bessel(v, b)
    require(max(sum(abs(x) for row in a for x in row) for a in (p, k))
            < S*2**((BITS-88)//2), "coefficient norm for the moment error")
    up, uk = projected(p, b), projected(k, b)
    moments = [gram(up, p, h) for h in range(3)]
    cross = [gram(up, k, h) for h in range(2)]
    out = gram(uk, k, 0)
    _, j, mass, _, mixed, rem = rows
    den = S**3
    for i, value in enumerate(out):
        for target, block in ((j, moments), (mixed, cross)):
            target[i] += F(v*v*block[1][i], den*(i+1))
            target[i+1] -= F(8*v*block[0][i], den*(i+1)*(i+2))
        mass[i] += F(v**3*moments[2][i], 2*den*(i+1))
        mass[i+1] -= F(4*v*v*moments[1][i], den*(i+1))
        mass[i+2] += F(32*v*moments[0][i], den*(i+2)*(i+3))
        rem[i] -= F(v*value, den*(i+1))
    print(f"Integrated {v//2} to {v}, starting shell {m}, "
          f"bidegree {A} x {b}.", flush=True)

def tail(x, j, power=1):
    """Positive exponential series if power=1, Bessel majorant for power=2."""
    ratio = F(x, (j+1)**power)
    require(ratio < 1, "tail ratio")
    return F(x**j, factorial(j)**power)/(1-ratio)


def check_errors():
    e = F(11, 4)
    def check_bessel(v, a, b, scale, error):
        # Positive series on the v side. On the truncated u side use |J0|<=1.
        tx = F(a+1, 8)*F(8**(a+1), factorial(a+1)**2)
        tx = max(tx, F(8**(a+1), factorial(a+1)**2))
        tx /= 1-F(8, (a+1)*(a+2))
        ty = e**8*tail(v, b+1, 2)
        rounded = F((a+1)**2*(b+1), scale)
        require(tx+ty+rounded < error, "Bessel rectangle and u derivative")
    check_bessel(64, core.A, core.B, core.S, core.EPS)
    eps = F(1, 10**22)
    for v, m, b, bits in SLABS:
        check_bessel(v, A, b, 1 << bits, eps)
        # Bound on the neglected full shells n<m. The upper bound decreases in v.
        lost = F()
        for n in range(1, m):
            require(v//2 > 2*n*(n-1), "decreasing exponential times powers")
            x = F(v, 2*n)
            envelope = sum(comb(n-1, k)*x**k/factorial(k) for k in range(n))
            lost += F(10, 27)**(v//(4*n))*envelope/n**3

        def d(j):
            return sum(comb(m, k+1)*2**k*comb(j, k) for k in range(m))/F(m)
        x = F(v, 2*m)
        # The derivative in u has the same upper estimate as the function here.
        utail = 2*tail(4, A)
        vtail = (2*e**4*d(b+1)*x**(b+1)/factorial(b+1)
                 /(1-x/(b+3-m)))
        require(x < b+3-m, "scaled v ratio")
        n = A+b
        herr = (2*bits+10+n)*d(n)+1
        cerr = (1+2*A)*herr+A
        roundoff = (cerr*e**(4+(v+2*m-1)//(2*m))+(A+1)**2*(b+1))/(1 << bits)
        require(lost+utail+vtail+roundoff < eps,
                f"hydrogen exterior rectangle {v}")
    # All integrations here are scaled to the observation interval, 0<=R<=8.
    # Include the Gram rounding error <= 2^-88, also after one u derivative.
    prod_err = 10*eps + F(2*A+1, 1 << 88)
    require(10*64**3*core.EPS + 2*8192**3*prod_err < F(2, 10**8),
            "column mass and derivative")
    require(10*64**2*core.EPS + 2*8192**2*prod_err < F(1, 10**11),
            "exchange, mixed exchange and derivatives")
    require(10*64*core.EPS + 2*8192*prod_err < F(1, 10**12),
            "Hankel tail")

# Errors for the values and R derivatives. The last two need only values.
ERRORS = [F(2, 10**12), F(2, 10**11), F(3, 10**8),
          F(2, 10**12), F(2, 10**11), F(2, 10**12)]
V = SLABS[-1][0]


def local_ranges(p, start, end, error):
    """Taylor coefficients about x=start/8, with rational R endpoints."""
    # Truncation and one final coefficient rounding simplify exact evaluation.
    deg = 108
    require(sum(abs(a)*(i+1) for i, a in enumerate(p) if i > deg)
            + F((deg+1)**2, PREC) < F(1, 10**13), "polynomial reduction")
    q = [int(a*PREC) for a in p[:deg+1]]
    x, delta = start/8, (end-start)/8
    powers = [x**i for i in range(deg+1)]
    degree = 1 if start == end else deg
    t = [sum(q[j]*comb(j, i)*powers[j-i] for j in range(i, deg+1))/PREC
         for i in range(degree+1)]
    value = sum(abs(t[i])*delta**i for i in range(1, len(t)))+error
    slope = sum(i*abs(t[i])*delta**(i-1)/8 for i in range(2, len(t)))+error
    return (t[0]-value, t[0]+value), (t[1]/8-slope, t[1]/8+slope)


def ranges(rows, a, b):
    return list(zip(*(local_ranges(p, a, b, e) for p, e in zip(rows, ERRORS))))


def endpoint(rows, r):
    (q, j, mass, _, _, _), _ = ranges(rows, 2*r, 2*r)
    require(q[0] > 0 and q[1] >= mass[0], "nonnegative mass")
    return (j[0]-core.lda(q[1])[1],
            j[1]+2*(q[1]-mass[0])/(V-2*r)-core.lda(q[0])[0])


def ratio(rows, left, right, orientation):
    """Enclose the signed first displacement divided by c_TF."""
    a, b = 2*left, 2*right
    x, y = endpoint(rows, left), endpoint(rows, right)
    require(max(orientation*z for z in x) < 0 < min(orientation*z for z in y),
            "two signs around the hydrogen root")
    (q, j, m, k, h, d), (dq, dj, dm, _, _, _) = ranges(rows, a, b)
    pi, pp = pi_interval()
    gap = V-b
    rem = q[1]-m[0]
    require(gap > 0 and rem >= 0 and d[1] >= 0 and k[0] > 0 and q[0] > 0,
            "tail signs")
    # g'(q)^3 = 48 q/pi^2, where g = pi times the LDA density.
    gl = root_bounds(48*q[0]/pp**2, 3)[0]
    gh = root_bounds(48*q[1]/pi**2, 3)[1]
    cross = root_bounds(8*rem*d[1]*V/gap, 2)[1]
    signal = (2*h[0]-gh*k[1]-cross, 2*h[1]-gl*k[0]+cross)
    require(dq[1] < 0, "diagonal decreases")
    dl = dj[0]-2*rem/(a*gap)-2*rem/gap**2-gl*dq[1]
    dh = dj[1]+2*((1+b/gap)*rem/a+max(0, dq[1]-dm[0]))/gap-gh*dq[0]
    require(dl <= dh and min(orientation*z for z in (dl, dh)) > 0,
            "slope oriented")
    # The derivative in the physical radial variable of pi*d is twice d/dR.
    coeff = [x/(2*y) for x in signal for y in (dl, dh)]
    return min(coeff), max(coeff)

ROOTS = [
    (541846, 541847, 1, 135, 140),
    (2595070, 2595076, -1, 3080, 3370),
    (3220126, 3220136, 1, 2250, 2820),
]


def control(rows):
    """Bernstein control points in x=r/4."""
    out = []
    n = 108
    fac = factorial(n)
    for row in rows:
        require(sum((1+i)*abs(x) for i, x in enumerate(row) if i > n)
                + F((n+1)**2+1+16*n, PREC) < F(1, 10**13),
                "control point reduction and splitting")
        a = [int(PREC*row[j])*(fac//comb(n, j)) for j in range(n+1)]
        out.append([sum(a[j]*comb(i, j) for j in range(i+1))//fac
                    for i in range(n+1)])
    return out


def gp(q):
    pi, pp = core.CPI
    return root_bounds(48*q/pp**2, 3)[0], root_bounds(48*q/pi**2, 3)[1]


def block_bounds(block, left, right):
    """Bound the integral of 4 r^2 times pi times the defect response."""
    # Weighted mean on [left,right], with weight r^2.
    n = len(block[0])-1
    length = right-left
    s = left/length
    require(s.denominator == 1, "dyadic block")
    s = int(s)
    weights = [s*s*(n+2)*(n+3)+2*s*(i+1)*(n+3)+(i+1)*(i+2)
               for i in range(n+1)]
    norm = sum(weights)*PREC
    q, _, _, k, h, _ = [F(sum(a*w for a, w in zip(row, weights)), norm)
                        for row in block]
    eq, _, em, ek, eh, ed = ERRORS
    lo, _, _, lk, lh, _ = [F(min(row), PREC)-e for row, e in zip(block, ERRORS)]
    hi, _, _, hk, hh, d = [F(max(row), PREC)+e for row, e in zip(block, ERRORS)]
    mass = F(max(x-y for x, y in zip(block[0], block[2])), PREC)+eq+em
    require(lo > 0 and mass >= 0 and d >= 0 and lk > 0, "mass bound signs")
    g0, g1 = gp(q)
    gmin, gmax = gp(lo)[0], gp(hi)[1]
    tail = root_bounds(8*mass*d*V/(V-2*right), 2)[1]
    spread_q, spread_k = hi-lo, hk-lk
    error = (tail+2*eh+g1*ek
             +g1/(3*q)*(hk*eq+spread_q*spread_k)
             +gmax*hk/(9*lo**2)*spread_q**2)
    vol = 4*(right**3-left**3)/3
    full = vol*(2*h-g1*k-error), vol*(2*h-g0*k+error)
    # Uniform pointwise bounds also cover an unknown subset of a block.
    part = min(0, 2*lh-gmax*hk-tail)*vol, max(0, 2*hh-gmin*lk+tail)*vol
    return full, part


def integrals(rows):
    r = [(F(l, 10**6), F(h, 10**6)) for l, h, *_ in ROOTS]
    regions = [((0, 0), r[0]), (r[1], r[2]), ((0, 0), (F(27, 32), F(29, 32))),
               ((0, 0), (4, 4))]
    results = [[0, 0] for _ in regions]
    scale = 10**16
    counts = [0]

    def visit(block, a, b, depth):
        # Refine the boundaries at the three roots a little further.
        if depth < 9 or (depth < 15 and any(a < h and b > l for l, h in r)):
            left, right = core.split(block)
            visit(left, a, (a+b)/2, depth+1)
            visit(right, (a+b)/2, b, depth+1)
            return
        counts[0] += 1
        full, partial = block_bounds(block, a, b)
        for i, ((l, h), (t, u)) in enumerate(regions):
            if b <= l or a >= u:
                continue
            low, high = full if h <= a and b <= t else partial
            results[i][0] += (scale*low)//1
            results[i][1] -= (-scale*high)//1

    visit(control(rows), F(0), F(4), 0)
    print("Integrated on", counts[0], "dyadic subintervals.")
    return [[F(v, scale) for v in pair] for pair in results]

def main():
    check_errors()
    rows = near()
    for slab in SLABS:
        include(rows, *slab)
    for i, (a, b, orientation, low, high) in enumerate(ROOTS, 1):
        left, right = F(a, 10**6), F(b, 10**6)
        lower, upper = ratio(rows, left, right, orientation)
        require(F(low, 1000) < lower <= upper < F(high, 1000), "displacement")
        print(f"Root {i} in ({a}, {b})/10^6, displacement coefficient",
              core.decimal_bounds((lower, upper), 6))
    require(ROOTS[1][3] > ROOTS[2][4], "outer negative shell thins")
    bounds = [(-380, -295), (-4660, -2920), (5920, 7860), (-45400, -38400)]
    for label, result, (a, b) in zip(("first", "second", "crossing", "ball"),
                                     integrals(rows), bounds):
        require(F(a, 10**6) < result[0] <= result[1] < F(b, 10**6),
                f"weighted integral for {label}")
        print(label, core.decimal_bounds(result, 10))
    print("Rational displacement and integrated response checks passed.")


if __name__ == "__main__":
    main()
