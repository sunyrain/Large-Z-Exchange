"""Finite checks accompanying Radial-Interface.tex.

The tests use whole spectral rows, including linear combinations. They
do not establish the uniform one-dimensional differential inequality.
"""
from fractions import Fraction as Q
from math import pi, sqrt, exp

import sympy as sp


def check(truth, label):
    if not truth:
        raise ArithmeticError(label)


def liouville():
    x = sp.Symbol('x', real=True)
    p = sp.Function('p', positive=True)(x)
    tau = sp.Function('T')(x)
    u = sp.Function('U')(tau)
    raw = sp.diff(u/sp.sqrt(p), x, 2)
    lhs = raw.subs(sp.diff(tau, x, 2), p.diff(x)).subs(tau.diff(x), p)
    rhs = (p**sp.Rational(3, 2) * sp.diff(u, tau, 2)
           + (3*p.diff(x)**2/(4*p**sp.Rational(5, 2))
              - p.diff(x, 2)/(2*p**sp.Rational(3, 2))) * u)
    check(sp.simplify(lhs-rhs) == 0, "Liouville transform")


def wronskian():
    # Dirichlet sine basis on (0, pi), before common normalization.
    count = 0
    x = sp.pi / 4
    for n in range(1, 15):
        for m in range(1, 16):
            if m == n:
                continue
            val = (sp.sin((n-m)*x)/(2*(n-m))
                   - sp.sin((n+m)*x)/(2*(n+m)))
            wr = (m*sp.sin(n*x)*sp.cos(m*x)
                  - n*sp.sin(m*x)*sp.cos(n*x))
            check(sp.simplify((n*n-m*m)*val-wr) == 0, ("Wronskian", n, m))
            count += 1
    return count


def oscillator():
    # H=-eps^2 d^2+x^2-1 with eps=1/(2n+1), states around n.
    cases, maximum = 0, 0.0
    for n in (8, 20, 60, 120):
        eps = 1/(2*n+1)
        for width in (0, 1, 2, 4):
            d = max(eps, 2*width*eps)
            for x in (0, .4, .85, .99, 1, 1+eps**(2/3), 1.5):
                y = x/sqrt(eps)
                state = [(pi*eps)**(-.25)*exp(-.5*y*y)]
                state.append(sqrt(2)*y*state[0])
                for j in range(1, n+width+1):
                    state.append(sqrt(2/(j+1))*y*state[j]
                                 - sqrt(j/(j+1))*state[j-1])
                # Squared norms of both evaluation functionals on the entire
                # spectral window. The sum is the exact maximizing square.
                band = list(range(n-width, n+width+1))
                val = sum(state[j]**2 for j in band)
                deriv = sum((sqrt(eps*j/2)*state[j-1]
                             - sqrt(eps*(j+1)/2)*state[j+1])**2 for j in band)
                v = max(sqrt(abs(x*x-1)), sqrt(d), (2*eps*x)**(1/3))
                ratio = max(val*eps*v/d, deriv*eps/(d*v))
                check(ratio <= 4, ("turn row", n, width, x, ratio))
                maximum = max(maximum, ratio)
                cases += 1
    return cases, maximum


def angular():
    # Verify the count including multiplicities, and the weighted glancing sum.
    count, worst = 0, 0.0
    for n in (10, 23, 54, 99, 183, 400):
        h = Q(1, n)
        for r in (Q(1, 2), Q(1), Q(3, 2)):
            entries = [(2*l+1, abs(h*h*l*(l+1)/(2*r*r)-1))
                       for l in range(4*n+1)]
            for i in range(10):
                t = h*2**i
                if t > 1:
                    break
                near = [(g, w) for g, w in entries if w <= t]
                m = sum(g for g, _ in near)
                check(m*h*h <= 4*t*r*r+(8*n+2)*h*h, "multiplicity")
                norm = sum(g/sqrt(max(h, w)) for g, w in near)*float(h)**2
                worst = max(worst, norm/sqrt(t))
                check(norm <= 30*sqrt(t), ("glancing sum", n, r, t))
                count += 1
    return count, worst


def powers():
    count = 0
    for b in (Q(1, 6), Q(1, 25), Q(1, 1000)):
        for i in range(1, 9):
            for j in range(1, 9):
                th, k = i*b/65, j*b/65
                inner = -Q(3, 2)+Q(3, 2)*(1-th)+(-2+b-k)/2
                separated = -1+(1-th)/2+(-1+b)/2
                reverse = -Q(3, 2)+Q(3, 2)*(1-th)+(-1+b-1+th)/2
                check(min(inner, separated, reverse) > -1+b/4,
                      ("band gain", b, th, k))
                count += 1
    return count


def main():
    liouville()
    print("Wronskian pairs", wronskian())
    print("Oscillator rows and maximum ratio", oscillator())
    print("Angular sums and maximum ratio", angular())
    print("Power tests", powers())
    print("PASS")


if __name__ == "__main__":
    main()
