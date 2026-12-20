"""Finite tests for Displaced-Edge.tex with mpmath and SymPy.

This compares two integrals for the axial profile, checks the prefactors,
and measures the local maximum using a test diagonal with the same cusp.
It does not test the spectral input or the error of a measured count.
"""
from fractions import Fraction as Q
from math import exp, log, pi, sqrt

import mpmath as mp
import sympy as sp


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def angular_checks():
    with mp.workdps(50):
        errors = []
        for value in ("0.003", "0.3", "1.2", "2.1", "3.0", "3.14"):
            v = mp.mpf(value)
            a = mp.sin(v)/v
            # Substitute u=sin(t)/t in the original integral. The integrand
            # is regular at zero up to a logarithm times a linear factor.
            def integrand(t):
                return mp.log(t/2)*(mp.sin(t)-t*mp.cos(t))/mp.sin(t)**2
            direct = a*mp.quad(integrand, [0, v/2, v])
            closed = mp.log(v/2)-a*mp.log(mp.tan(v/2))
            errors.append(float(abs(direct-closed)))
        check(max(errors) < 1e-40, "angular antiderivative")
        return max(errors)


def gauss(n):
    # Nodes and weights on [0, 1] used for the two-dimensional integral.
    x, w = mp.gauss_quadrature(n, "legendre")
    return [(float((1+t)/2), float(s/2)) for t, s in zip(x, w)]


def axial_double(eta, quadrature):
    # Integrate the original difference of square roots in x and y.
    # x = exp(1)*sin(theta)^2 removes fractional endpoint powers.
    total = 0.0
    for r, wr in quadrature:
        theta = pi*r/2
        x = exp(1)*float(mp.sin(theta))**2
        jac = exp(1)*pi/2*float(mp.sin(2*theta))
        t = x*(1-log(x))
        ymax = sqrt(2*x*t+eta*t*t)
        inner = 0.0
        for s, ws in quadrature:
            y = ymax*s
            d = y*y/(sqrt(x*x+eta*y*y)+x)
            inner += ws*(t-d)
        total += wr*jac*x*ymax*inner
    return 6*total/pi


def axial_single(eta):
    with mp.workdps(36):
        j = mp.quad(lambda s: mp.exp(-4*s)*mp.sqrt(2*s+eta*s*s),
                    [0, 1, mp.inf])
        return float(3*mp.exp(4)/(2*mp.pi)*j)


def profiles():
    with mp.workdps(26):
        nodes = gauss(54)
        err = []
        for eta in (0.0, 0.001, 0.02, 0.25, 1.0, 4.0):
            err.append(abs(axial_double(eta, nodes)-axial_single(eta)))
        check(max(err) < 1e-10, "double versus single axial integrals")
        f0 = 3*sqrt(2)*exp(4)/(32*sqrt(pi))
        check(abs(axial_single(0)-f0) < 1e-13, "zero value")
        for eta in (0.01, 0.005, 0.001):
            model = 1+3*eta/32-15*eta**2/2048
            check(abs(axial_single(eta)/f0-model) < 0.01*eta**3,
                  ("crossing expansion", eta))
        return max(err), f0


def max_checks():
    # Synthetic normalized diagonal p(r)/p(0)=exp(-2r), exact leading cusp.
    # Work with the full angular formula and implicit root at finite L.
    with mp.workdps(64):
        ans = []
        for rad, LL in (("0.025", 1200), ("0.04", 800), ("0.25", 120)):
            R, L = mp.mpf(rad), mp.mpf(LL)
            base = 2+mp.log(mp.pi*R/4)

            def root(B):
                x = mp.mpf(1)
                for _ in range(8):
                    x -= (2*L*(x-1)+2*x*mp.log(x)-B*x)/(2*L+2*mp.log(x)+2-B)
                return x

            rho0 = root(base)
            tau = L+mp.log(rho0)+1-base/2
            h = 2/mp.pi*mp.exp(-R*tau)

            def radial(x):
                a = h*x
                v = mp.pi*(1-a)
                for _ in range(7):
                    v -= (mp.sin(v)-a*v)/(mp.cos(v)-a)
                B = 2+mp.log(R/2)+mp.log(v/2)-a*mp.log(mp.tan(v/2))
                return (-2*R*a-4*mp.log(root(B)/rho0))/(2*h/tau)

            lo, hi = mp.mpf("0.75"), mp.mpf("1.25")
            for _ in range(80):
                left, right = (2*lo+hi)/3, (lo+2*hi)/3
                if radial(left) < radial(right):
                    lo = left
                else:
                    hi = right
            xx = (lo+hi)/2
            ans.append((float(xx), float(radial(xx))))
            check(abs(xx-1) < mp.mpf("1e-8") and
                  abs(radial(xx)-1) < mp.mpf("1e-8"), ("maximum", R, L))
        return ans


def exact_checks():
    r, d, u = sp.symbols("r d u", positive=True)
    check(sp.integrate(r**2*(u-d*r), (r, 0, u/d)) == u**4/(12*d**3),
          "outer radial integral")
    far = 4*sp.sqrt(2)/sp.pi*sp.gamma(sp.Rational(5, 2))**2/sp.gamma(5)
    check(sp.simplify(far-3*sp.sqrt(2)/32) == 0, "far coefficient")
    critical = 16*(sp.Rational(3, 8))**sp.Rational(5, 2)/far
    check(sp.simplify(critical-6*sp.sqrt(3)) == 0, "critical coefficient")
    b, v, t = sp.symbols("b v t")
    rho = 1+b*t/2+b*(b-2)*t**2/4
    eta = 16*v*t*(1+(b/2-1)*t)
    expansion = sp.expand(rho**3*(1+3*eta/32-15*eta**2/2048))
    check(sp.expand(expansion.coeff(t, 1)-3*(b+v)/2) == 0, "first shift")
    target = sp.Rational(3, 2)*((b+v)**2-(b+v)-9*v**2/4)
    check(sp.expand(expansion.coeff(t, 2)-target) == 0, "second shift")
    check(sum(Q(41, 12)**j/int(sp.factorial(j)) for j in range(10))
          > Q(272, 9), "strict sign")


if __name__ == "__main__":
    print("angular primitive maximum difference", angular_checks())
    print("axial quadrature maximum difference and F(0)", profiles())
    print("scaled maxima of test cusp", max_checks())
    exact_checks()
    print("PASS displaced edge checks")
