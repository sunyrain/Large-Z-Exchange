"""Checks for Finite-Exchange.tex, using only the core repository environment.

The Coulomb cutoff interval uses rational bounds. The table checks use the
recorded floating point data. None of the checks bounds the error in the
total coefficient or verifies the semiclassical estimates.
"""

from csv import DictReader
from fractions import Fraction as Q
from math import factorial, fsum, isfinite, log, pi, sqrt
from pathlib import Path

import sympy as sp

DATA = Path(__file__).resolve().with_name("finite_part")


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def cutoff_interval(n=96):
    """Rational enclosures from the series in Theorem 5."""
    def logarithm(x):
        t = 2*sum(x**(2*j+1)/(2*j+1) for j in range(n))
        return t, t+2*x**(2*n+1)/((2*n+1)*(1-x*x))

    def atan(x):
        t = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
        return sorted((t, t+(-1)**n*x**(2*n+1)/(2*n+1)))

    l2, u2 = logarithm(Q(1, 3))
    l3, u3 = logarithm(Q(1, 2))
    a, b = atan(Q(1, 5))
    c, d = atan(Q(1, 239))
    lp, up = 16*a-4*d, 16*b-4*c
    check(3 < lp < up < 4, "Machin bounds")
    harmonic = [Q(0)]
    for j in range(1, 2*n):
        harmonic.append(harmonic[-1]+Q(1, j))
    v = sum(Q(factorial(j)**2, factorial(2*j+1)) *
            (harmonic[2*j+1]-harmonic[j]) for j in range(n))
    w = v+Q(4, 3)*Q(1, 4)**n
    lo = Q(11, 24)*l2+Q(17, 216)-u3/18-10*w/27
    hi = Q(11, 24)*u2+Q(17, 216)-l3/18-10*v/27
    check(lo < hi < 0, "numerator sign")
    lo, hi = lo/lp**2, hi/up**2
    check(Q("-0.0099998689531550") < lo < hi < Q("-0.0099998689531549"),
          "Coulomb interval")
    check(hi-lo < Q(1, 10**58), "interval width")
    return lo, hi


def decimals(bounds, digits):
    lo, hi = bounds
    size = 10**digits
    a = lo*size//1
    b = -((-hi)*size//1)
    check(a < b < 0, "negative interval")
    return "["+", ".join("-0."+str(abs(v)).zfill(digits) for v in (a, b))+"]"


def zero(x, label):
    check(sp.cancel(x) == 0, label)


def parabolic_checks():
    q, m, e, L, l, l3, cl = sp.symbols("q m e L l l3 cl")
    r = sp.Rational
    # Cutoff inversion, using the square of the positive ratio.
    inv = 1+3*m*e-(3*m**2/2+r(7, 6))*e**2
    cutoff = (inv**2+e**2/3)**2-(inv**2+e**2-2*m*e*inv)**3
    check(all(sp.expand(cutoff).coeff(e, j) == 0 for j in range(3)),
          "midpoint ratio")
    b = 5*(1-3*m*m)/96
    h = (1+2*m*q+q*q)/(1+m*q+q*q/3)**2
    zero(sp.series(h/sp.sqrt(1+m*q+q*q/4), q, 0, 3).coeff(q, 2)-4*b,
         "Barker logarithm")
    p2 = (r(4, 3)-4*m**2)*L+2*m**2-1
    P = ((1+q*q)**2-4*m*m*q*q)/(1+q*q/3)**2
    zero(sp.series(P*(L-sp.log(1+q*q-2*m*q)), q, 0, 3).removeO()
         -L-2*m*q-p2*q*q, "midpoint series")
    def moment(expr):
        p = sp.Poly(expr, m, L)
        dist = {(0, 0): 2, (2, 0): r(2, 3), (0, 1): 6*l-4,
                (2, 1): 2*l-r(16, 9)}
        return sum(dist[key]*v for key, v in p.terms())
    lower = L*(sp.expand(inv**2).coeff(e, 2))/4+m*inv.coeff(e, 1)+p2*l
    adjust = moment(lower)
    zero(adjust-r(5, 3)-11*l/18, "cutoff adjustment")
    bL = moment(b*L)/2
    bLL = 5*moment(m**2*L)/48
    zero(bL-r(5, 144), "first moment")
    zero(bLL-5*l/24+r(5, 27), "second moment")

    a = 1+q*q
    scale = 1/(2*q**3*(1+q*q/3)**2)
    A = scale*moment((a*a-4*m*m*q*q)*L)
    E = 4/(q*q+3)+1/(2*q*q)
    T = 4*q/(9*(q*q+3))+7/(9*q)+1/(9*q**3)
    C = -4*q/(9*(q*q+3))+4*q/(q*q+3)**2+4/(9*q)+2/(3*q**3)
    lp, lm = sp.symbols("lp lm")

    def primitive(v, value):
        return 2*(a*v*v-v**3/3)*value-a*v*v/2+v**3/9

    raw = -scale*(primitive((1+q)**2, lp)-primitive((1-q)**2, lm))/(2*q)
    zero(raw-C-sp.diff(E, q)*(lp+lm)
         -(sp.diff(T, q)-16/(9*(q*q+3)))*(lp-lm), "angular polynomials")
    lower = -E*sp.log(1-q*q)-T*sp.log((1+q)/(1-q))
    zero(sp.series(lower, q, 0, 1).removeO().coeff(q, 0)+r(61, 54),
         "boundary at zero")
    rat = A+C+(2*T-2*q*E)/(q*q-1)
    primitive_rat = (2*sp.log(q*q+3)/9-2*(18*l-11)/(3*(q*q+3))
                     -sp.log(q*q-1)/2+5*sp.log(q)/9-(27*l-14)/(18*q*q))
    zero(rat-sp.diff(primitive_rat, q), "rational primitive")
    J = -r(61, 54)+4*l-r(22, 9)-2*l3/9-80*cl/27
    zero((J+adjust)/4-3*bLL-2*l*bL -
         (11*l/24+r(17, 216)-l3/18-20*cl/27), "closed form")


def nuclear_checks():
    """Clear the common exponential before each polynomial comparison."""
    u, v, h, x, m = sp.symbols("u v h x m")
    for n in range(1, 9):
        p = [sp.laguerre(j, u/n).expand() for j in range(n+1)]
        A, B = n*(p[n-1]-p[n]), (p[n-1]+p[n])/2

        def derivative(a):
            return sp.diff(a, u)-a/(2*n)

        zero(derivative(A)-B, "Laguerre derivative")
        zero(derivative(B)-(1/(4*sp.Integer(n)**2)-1/u)*A, "Laguerre equation")
        diag = sum(t*t for t in p[:-1])/n
        zero(diag-B**2-(1/u-1/(4*sp.Integer(n)**2))*A**2, "projector diagonal")
        cd = (u-v)*sum(t*t.subs(u, v) for t in p[:-1])/n
        zero(cd-A*B.subs(u, v)+B*A.subs(u, v), "shell numerator")
    zero(sp.integrate(x*(u+v-x), (x, u, u+h)) -
         h*(u*v+h*((v-u)/2-h/3)), "nuclear weight")
    for j in range(1, 21):
        zero((sp.diff(sp.legendre(j+1, x), x)-sp.diff(sp.legendre(j-1, x), x))
             - (2*j+1)*sp.legendre(j, x), "panel primitive")
    # Time change at a midpoint. Values at the phase midpoint are represented
    # by h, h', h'', and the time cutoff by the phase increment u.
    a, b, c = sp.symbols("a b c")
    y = -a*u**2/(8*h)

    def primitive(t):
        return h*t+a*t*t/2+b*t**3/6+c*t**4/24

    delta = sp.expand(primitive(y+u/2)-primitive(y-u/2))
    zero(delta.coeff(u, 1)-h, "time cutoff")
    zero(delta.coeff(u, 3)-b/24+a**2/(8*h), "cubic time adjustment")
    # k'= -m V', k''= -m' V'-m^2 k V''.
    k, g, r, j = sp.symbols("k g r j")
    mprime = (1-m*m)*(k/r-g/k)
    invsecond = (mprime*g+m*m*k*j)/k**2+2*m*m*g*g/k**3
    H = m*m*j+(1-m*m)*g/r
    B = (3*m*m-1)*g*g/(8*k*k)+H/6
    zero((B-H/24)/k-invsecond/8, "two logarithmic coefficients")


def rows(file):
    with (DATA / file).open(newline="", encoding="ascii") as src:
        return list(DictReader(src))


def close(x, y, tol, label):
    check(isfinite(x) and abs(x-y) <= tol, label)


def recorded_tables(cutoff):
    nuclear = rows("nuclear.csv")
    check(len(nuclear) == 485, "nuclear table")
    for X, N in ((512, 1024), (1536, 3072), (3072, 5120), (4096, 7168)):
        data = [a for a in nuclear if int(a["X"]) == X]
        radii = list(range(4, min(640, int(X*.33)), 4))
        check(len(data) == len(radii), "panel count")
        for a, x in zip(data, radii):
            check(int(a["N"]) == N and int(a["m"]) == int(48+.225*X**3/N**2),
                  "shell resolution")
            B = float(a["B"])
            check(2*B == x*x, "radius")
            e = float(a["exchange"])-float(a["lda"])-7*log(B)/(24*pi**2)
            close(e, float(a["renormalized"]), 3e-13, "ball subtraction")
            mass = float(a["mass_deficit"])
            check(mass >= 0, "mass deficit")
            close(2*mass/(X*X-2*B), float(a["outer_estimate"]), 1e-16,
                  "outer tail")

    def block(c):
        weights = [max(0., 1-((x-1.5*c)/(.5*c))**2)**4 for x in radii]
        return tuple(fsum(w*float(a[column]) for w, a in zip(weights, data))/fsum(weights)
                     for column in ("renormalized", "outer_estimate"))

    for c, target in ((128, .004377801912107071), (160, .004377499821755876),
                      (192, .004377210861258938)):
        close(block(c)[0], target, 5e-15, "weighted grid")
    raw, size = block(160)
    N0 = raw+size/2
    print("Nuclear table", len(nuclear), "block", raw, "outer estimate", size)

    orbit = rows("orbit.csv")
    check(len(orbit) == 157, "orbit table")

    def grid(tag, n, end):
        table = [a for a in orbit if a["part"] == tag and int(a["n"]) == n]
        left = 0.
        for a in table:
            check(float(a["left"]) == left < float(a["right"]), "panel endpoints")
            left = float(a["right"])
        check(left == end, "terminal panel")
        return fsum(float(a["term"]) for a in table)
    for group, orders in (("central", [72, 96, 144, 188, 232]),
                          ("first", [28, 36, 48, 56, 68, 88])):
        for j, n in enumerate(orders):
            end = (22, 28) if group == "central" else (24, 30)
            check(isfinite(grid(group, n, end[j >= len(orders)-2])), "grid")
    center = grid("central", 232, 28)
    first = grid("first", 88, 30)
    close(center, -.000801335759398, 1e-14, "central")
    close(first, .075660146198532, 1e-14, "first")
    scale = .009619966267913454
    print("Orbit table", len(orbit), "central and first", center, first)

    returns = rows("windings.csv")
    check(len(returns) == 340, "return table")
    for tag, N, target in (("split", 32, .00588306570878), ("long", 100, .00588279101235),
                           ("fine", 52, .00588259779244), ("extended", 160, .00588265278507)):
        hist = [a for a in returns if a["grid"] == tag]
        check([int(a["lap"]) for a in hist] == list(range(2, N+1)), "return ordering")
        check(all(int(a["final"]) == N and float(a["term"]) > 0 for a in hist),
              "return sign or count")
        tail = scale*(pi*pi/6-fsum(1/(j*j) for j in range(1, N+1)))
        total = fsum(float(a["term"]) for a in hist)+tail
        close(total, target, 1e-14, "leading return tail")
        print(tag, N, "including leading tail", total)
    loc = (3-.5772156649015329-log(2)+(2/3)*2.1123044198982185)/(9*pi*pi)
    upper = log(.8611689687498906)/(12*pi*pi)
    CT = fsum([N0, loc, upper, -cutoff, center, first, total])
    close(CT, .12918245040669, 2e-13, "assembly")
    print("Floating coefficient from stored values", format(CT, ".10f"))
    print("No interval claimed for the total coefficient.")


if __name__ == "__main__":
    limits = cutoff_interval()
    print("Coulomb cutoff enclosure", decimals(limits, 52))
    parabolic_checks()
    nuclear_checks()
    print("PASS angular primitives, midpoint identities, 8 shells and 20 panel primitives")
    recorded_tables(float(limits[0]))
