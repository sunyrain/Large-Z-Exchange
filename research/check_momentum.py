"""Independent finite checks for Momentum-Scott.tex.

The radial tests use position-space Laguerre functions, then a separate
calculation in the spherical momentum basis. Floating-point tests are
diagnostics. The TF enclosure is checked in check_tf_certificate.py.
"""
from fractions import Fraction as Q
from math import comb, factorial as fac

import mpmath as mp
import sympy as sp


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def radial(n, l):
    # For x=2r/n, use the reduced square x^(2*l+2) exp(-x) L(x)^2.
    a = [Q((-1)**j * comb(n+l, n-l-1-j), fac(j))
         for j in range(n-l)]
    moments = [sum(c*d*fac(2*l+2+i+j-s)
                   for i, c in enumerate(a) for j, d in enumerate(a))
               for s in range(3)]
    norm, one, two = moments
    check(norm == Q(2*n*fac(n+l), fac(n-1-l)), "Laguerre norm")
    v, v2 = Q(2, n)*one/norm, Q(4, n*n)*two/norm
    check(v == Q(1, n**2), "virial")
    check(v2 == Q(2, n**3*(2*l+1)), "inverse square")
    return 4*v2 - 4*v/n**2 + Q(1, n**4)


def gegenbauer(d, b, x):
    u, v = Q(1), 2*b*x
    if not d:
        return u
    for j in range(2, d+1):
        u, v = v, (2*(j+b-1)*x*v-(j+2*b-2)*u)/j
    return v


def diagonal(n, x):
    # Multiply the spherical diagonal per spin by 4*pi^2.
    s = 0
    for l in range(n):
        c = gegenbauer(n-l-1, l+1, x)
        w = Q(2**(2*l+1)*fac(n-l-1)*n*fac(l)**2, fac(n+l))
        s += (2*l+1)*(1-x*x)**l*c*c*w
    return s


def shells():
    count = diag = 0
    for n in range(1, 21):
        fourth = sum(2*(2*l+1)*radial(n, l) for l in range(n))
        check(fourth == Q(10, n*n), "fourth moment by radial shell")
        count += n
        for j in range(-5, 6):
            x = Q(j, 5)
            check(diagonal(n, x) == 2*n*n, "hyperspherical addition")
            diag += 1
    print("PASS radial hydrogen states", count, "and spherical diagonals", diag)


def symbols():
    # p is the magnitude of q, t that of q', c the cosine between them.
    p, t, c, n, z = sp.symbols("p t c n z", positive=True)
    a, b = 2/(1+p*p), 2/(1+t*t)
    chord = a*a*p*p + b*b*t*t - 2*a*b*p*t*c + (a-b)**2
    check(sp.cancel(chord-a*b*(p*p+t*t-2*p*t*c)) == 0, "chord")
    jac = a**2*sp.sqrt(sp.factor(sp.diff(p*a, p)**2+sp.diff(a, p)**2))
    check(sp.simplify(jac-a**3) == 0, "surface measure")
    m = 2*n**3*(2/(1+(p*n)**2))**4*n**2/(2*sp.pi**2)
    check(sp.cancel(m-16*n**5/(sp.pi**2*(1+n**2*p**2)**4)) == 0, "spin shell")
    for s, moment in ((0, 2*n**2), (2, 2), (4, 10/n**2)):
        a = sp.Rational(3+s, 2)
        shell = (32/sp.pi)*n**(2-s)*sp.gamma(a)*sp.gamma(4-a)/6
        check(sp.simplify(shell-moment) == 0, "beta shell")
    r = 1+z*z
    lower = (1-(z*z/r)**3)/6
    upper = (sp.log(r)+3/r-3/(2*r*r)+1/(3*r**3)-sp.Rational(11, 6))/2
    check(sp.cancel(sp.diff(lower, z)+z**5/r**4) == 0, "third primitive")
    check(sp.cancel(sp.diff(upper, z)-z**7/r**4) == 0, "fifth primitive")
    check(lower.subs(z, 0) == sp.Rational(1, 6) and upper.subs(z, 0) == 0,
          "cutoff endpoints")
    print("PASS stereographic Jacobian, shell mass, kinetic and endpoint primitives")


def mellin(s):
    return 16/(3*mp.pi)*mp.gamma((s+3)/2)*mp.gamma((5-s)/2)*mp.zeta(s-2)


def numerical():
    # These high precision checks do not enter the rational TF certificate.
    with mp.workdps(110):
        tiny = mp.mpf("1e-30")
        third = 32/(3*mp.pi)*(mp.euler+mp.mpf(3)/4)
        fifth = -64/mp.pi*(mp.diff(mp.zeta, 3)+mp.mpf(11)/12*mp.zeta(3))
        for sign in (-1, 1):
            u = sign*tiny
            x = mellin(3+u)-32/(3*mp.pi*u)
            y = mellin(5-u)-64*mp.zeta(3)/(mp.pi*u)
            check(abs(x-third) < 100*tiny, "third regular part")
            check(abs(y-fifth) < 100*tiny, "fifth regular part")
        check(abs(mellin(4)-5*mp.pi**2/3) < mp.mpf("1e-80"), "fourth")
        for s in (mp.mpf("3.25"), mp.mpf("4.25"), mp.mpc("3.95", "2.375")):
            # Invert the infinite half of the radial integral.
            i = mp.quad(lambda x: (x**(s+2)+x**(4-s))/(1+x*x)**4, [0, 1])
            check(abs(64*i*mp.zeta(s-2)/mp.pi-mellin(s)) < mp.mpf("1e-55"),
                  "Mellin integral")
        # Logarithmic divergence at five, with the cutoff imposed separately
        # on each shell. Bound the positive remainder by a summable majorant.
        for L in (1, 3, 13, 80):
            y = mp.mpf("0")
            for n in range(1, 301):
                q = 1/mp.mpf(1+(n*L)**2)
                term = (-mp.log1p(-q)+3*q-3*q**2/2+q**3/3)/2
                check(0 < term <= mp.mpf(2)/(n*L)**2, "fifth radial cutoff error")
                y += term/n**3
            check(y < 2*mp.zeta(5)/L**2, "sum of fifth errors")
        print("PASS Mellin continuation and two finite parts (diagnostic)",
              mp.nstr(third, 20), mp.nstr(fifth, 20))


def powers():
    # All entries are exponents of h, except the two cusp regimes in t.
    b, l, x = Q(6, 7), -Q(2, 7), Q(39, 40)
    check(b+5*l/2 == 1-b == Q(1, 7), "window costs")
    check(-l/4 == (1-b)/2 == Q(1, 14), "column split")
    check(Q(1, 4)-3*Q(1, 14) == Q(1, 28), "point evaluation")
    check(Q(1, 14)-Q(5, 77) == Q(1, 154), "upper cutoff")
    check(Q(3, 4)*Q(8, 35) == Q(2, 5)-Q(8, 35) == Q(6, 35), "bulk")
    check(Q(1, 8)-2*Q(1, 20) > Q(1, 320) == Q(1, 16)*Q(1, 20),
          "uniform cusp")
    for j in range(1025):
        s = 3-Q(j, 1024*560)
        margins = [x*s-3+Q(3, 35), x*(s-2), 2+x*(s-5),
                   x*(s-3)+(1-x)/14, Q(1, 154)]
        check(min(margins)>0, "matching interval")
        if j==0:
            check(min(margins) == Q(1, 560), "matching exponent")
    print("PASS rational powers and 1025 matching margins")


if __name__ == "__main__":
    shells()
    symbols()
    numerical()
    powers()
