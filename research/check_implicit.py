"""Finite tests for Implicit-Count.tex using SymPy and the standard library.

The cumulative masses are integrated directly against scaled arcsine
probability laws. Numerical diagnostics do not certify the remainder
for the discrete orthogonal polynomials or the measured atom.
"""
from fractions import Fraction as Q
from math import acos, asin, cos, factorial, floor, log, pi, prod, sin

import sympy as sp


def require(ok, label):
    if not ok:
        raise ValueError(label)


def angle(tau):
    lo, hi = 0.0, pi
    for _ in range(70):
        v = (lo+hi)/2
        if v < (1+2*tau)*sin(v):
            lo = v
        else:
            hi = v
    return (lo+hi)/2


def cumulative(z, upper, panels):
    # For X ~ arcsine on [0,sin(theta)^2], integrate
    # P(X >= z^-2) with ds/dtheta. The change of variable at both
    # endpoints removes the square-root singularities.
    lower = asin(1/z)
    end = min(upper, pi-lower)
    if end <= lower:
        return 0.0

    def f(k):
        if k == 0 or k == panels:
            return 0.0
        phi = (pi/2)*(k/panels)
        v = lower+(end-lower)*sin(phi)**2
        mass = 2/pi*acos(min(1.0, 1/(z*sin(v))))
        ds = (sin(v)-v*cos(v))/(2*sin(v)**2)
        return mass*ds*(end-lower)*sin(2*phi)

    return pi/(6*panels)*sum((4 if i % 2 else 2)*f(i)
                              for i in range(1, panels))


def choose_nodes(ell, k, panels):
    theta = angle(k/ell)
    selected = []
    for n in range(ell+1, 40*(ell+k)**2):
        z = n/ell
        index = floor(ell*cumulative(z, theta, panels)+0.5)
        require(index-len(selected) in (0, 1), ("density cap", ell, k, n))
        if theta >= pi/2 and z*sin(theta) <= 1:
            require(index == n-ell, ("saturation", ell, k, n))
        if index > len(selected):
            if theta < pi/2:
                require(z*sin(theta) >= 1, ("support", ell, k, n))
            selected.append(n)
        if index == k:
            return selected
    raise ArithmeticError("final quantile not reached")


def quantiles():
    largest = 0
    count = 0
    for ell, k in [(4, 1), (6, 1), (8, 2), (3, 3), (4, 6), (6, 7), (8, 9)]:
        low = choose_nodes(ell, k, 96)
        fine = choose_nodes(ell, k, 192)
        require(low == fine, ("quadrature refinement", ell, k))
        largest = max(largest, fine[-1])
        count += len(fine)
    return count, largest


def square_nodes():
    cases = 0
    maximum = Q(0)
    for m in [3, 6, 9, 16, 32, 48]:
        ns = [m**5//i for i in range(1, m+1)]
        xs = [Q(m**10, n*n) for n in ns]
        require(len(set(ns)) == m and min(ns) >= m**4, "distinct nodes")
        for i in range(1, m+1):
            ideal = prod(Q(j*j, abs(i*i-j*j))
                         for j in range(1, m+1) if i != j)
            require(ideal == Q(2*factorial(m)**2,
                               factorial(m-i)*factorial(m+i)) <= 2,
                    ("square interpolation", m, i))
            for x in [Q(-4, m**70), Q(0), Q(4, m**70)]:
                value = prod(abs((x-u)/(xs[i-1]-u))
                             for u in xs if u != xs[i-1])
                maximum = max(maximum, value)
                require(value < Q(21, 10), ("rounded interpolation", m, i))
                cases += 1
    return cases, float(maximum)


def angular_identity():
    # g' = 2 log(b/4) and a=1/(1+2s) give an elementary cancellation.
    a, u, H, H2, q, b = sp.symbols("a u H H2 q b", positive=True)
    original = 1+a-sp.log(a)+a*sp.integrate(sp.log(u)/u**2, (u, a, 1))
    require(sp.simplify(original-2) == 0, "angular cancellation")
    rho = 1+b*q/2+b*(b-2)*q**2/4
    root = 2*(rho-1)+q*(2*rho*sp.log(rho)-rho*b)
    require(sp.expand(sp.series(root, q, 0, 3).removeO()) == 0, "root series")
    mean = sp.series(rho**3, q, 0, 3).removeO().expand().xreplace({b**2: H2, b: H})
    gamma = (H2-H)/2-H**2/4
    centre = 1+H*q/2+gamma*q**2
    diff = sp.expand(sp.series(centre**3-mean, q, 0, 3).removeO())
    require(diff == 0, "critical displacement")
    e, r = sp.symbols("e r", positive=True)
    require(sp.integrate(r**2*(e-2*r), (r, 0, e/2)) == e**4/96,
            "endpoint volume")


def solve_boundary(L, b, sigma):
    lo, hi = 0.5, 2.0
    for _ in range(72):
        x = (lo+hi)/2
        residual = 2*L*(x-1)+2*x*log(x)-x*b+sigma
        if residual > 0:
            hi = x
        else:
            lo = x
    return (lo+hi)/2


def sample_boundary():
    tested = 0
    for L in (8, 15, 30, 60, 120):
        for b in (-3, -0.5, 0.0, 1.25, 2.5):
            for sigma in (-L/4, 0, L/4):
                x = solve_boundary(L, b, sigma)
                require(abs(2*L*(x-1)+2*x*log(x)-x*b+sigma) < 1e-12,
                        ("boundary", L, b, sigma))
                if sigma == 0:
                    quadratic = 1+b/(2*L)+b*(b-2)/(4*L**2)
                    require(abs(x-quadratic) < 20/L**3, "root remainder")
                tested += 1
    return tested


if __name__ == "__main__":
    print("quantile count and largest selected shell", quantiles())
    print("rounded interpolation cases and largest coefficient", square_nodes())
    angular_identity()
    print("boundary cases", sample_boundary())
    print("PASS implicit count checks")
