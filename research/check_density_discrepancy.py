"""Exact companion calculations for Density-Discrepancy.tex.

Finite Laguerre moments and matrix tests do not establish the analytic
propagation, nonreturn, or many-body estimates.
"""
from fractions import Fraction as Q
from math import comb, factorial

import sympy as sp


def check(value, what):
    if not value:
        raise ArithmeticError(what)


def hydrogenic_radial(n, ell):
    """Integrate the two radial moments by expanding the Laguerre polynomial."""
    k = n - ell - 1
    alpha = 2 * ell + 1
    poly = [Q((-1)**j * comb(k + alpha, k - j), factorial(j))
            for j in range(k + 1)]
    pref = Q(4 * factorial(k), n**4 * factorial(n + ell))

    def moment(p):
        s = sum(x * y * factorial(j + m + 2*ell + p)
                for j, x in enumerate(poly) for m, y in enumerate(poly))
        return pref * Q(n, 2)**(p + 1) * s

    return moment(2), moment(1)


def shells(stop):
    count = 0
    for n in range(1, stop + 1):
        mass, attraction = 0, 0
        for ell in range(n):
            m, a = hydrogenic_radial(n, ell)
            check((m, a) == (1, Q(1, n*n)), ("radial", n, ell))
            mass += 2 * (2*ell + 1) * m
            attraction += 2 * (2*ell + 1) * a
            count += 1
        check((mass, attraction) == (2*n*n, 2), ("shell", n))
    return count


def endpoint():
    # Polynomial C^2 window on t=n/sqrt(T). The induced F(u) = g(1/sqrt(2u))
    # changes on [1/8,1/2], a fixed rescaling of the transition convention.
    def g(x):
        if x < 1:
            return Q(1)
        if x >= 2:
            return Q(0)
        y = x - 1
        return 1 - 15*y**4 + 24*y**5 - 10*y**6

    integral = 1 + Q(1) - Q(15, 5) + Q(24, 6) - Q(10, 7)
    errors = []
    for m in (1, 2, 4, 8, 16, 32, 64, 128):
        discrete = 2 * sum(g(Q(j, m)) for j in range(1, 2*m + 1))
        continuum = 2 * m * integral
        res = discrete - continuum + 1
        check(abs(res) <= Q(1, m**3), ("endpoint remainder", m, res))
        errors.append(res)
    # Radial beta integral after r = sin(theta)^2/u.
    t = sp.symbols("t", positive=True)
    beta = sp.integrate(2 * sp.sin(t)**2 * sp.cos(t)**2, (t, 0, sp.pi/2))
    check(sp.simplify(4 * sp.sqrt(2) * beta / sp.pi - 1/sp.sqrt(2)) == 0,
          "phase-space normalization")
    return errors[-1]


def matrix_slices():
    """Noncommuting finite spinless matrices in a spectral basis."""
    eye, pos = sp.eye(4), sp.diag(0, 0, 1, 1)
    neg = eye - pos
    tested = 0
    for i in range(1, 5):
        u = sp.Matrix([1, i, -2, 1])
        w = sp.Matrix([i, -2, 3, 4])
        rot = eye - 2*u*u.T/(u.dot(u))
        change = eye - 2*w*w.T/(w.dot(w))
        g = rot * sp.diag(1, sp.Rational(2, 3),
                          sp.Rational(1, 5), 0) * rot.T
        chi = change * sp.diag(1, 0, sp.Rational(1, 3), 1) * change.T
        check(neg*chi != chi*neg and neg*g != g*neg, "noncommutation")

        def cost(p):
            return pos*chi*p*chi*pos + neg*chi*(eye-p)*chi*neg

        for p in (g, neg):
            t = chi*p - neg*chi
            check(t*t.T == cost(p) - chi*p*(eye-p)*chi, "block identity")
        s = cost(g) + cost(neg)
        diff = chi*(g-neg)*chi
        check((2*s - diff*diff).is_positive_semidefinite is True,
              "two-sided square")
        for j in range(4):
            band = sp.diag(*(int(k == j) for k in range(4)))
            lower = sp.diag(*(int(k <= j) for k in range(4)))
            for k in range(4):
                x = change[:, k]
                lhs = (x.T * band * diff * lower * x)[0]**2
                rhs = 2*(x.T * lower * x)[0]*(x.T * band * s * band * x)[0]
                check(lhs <= rhs, ("triangle", i, j, k))
                tested += 1
    return tested


def shell_powers():
    """Independent bookkeeping with R=h^r and mu=h^m."""
    count = 0
    for sigma in (Q(1, 6), Q(3, 1024), Q(1, 10000)):
        for j in range(-200, 600):
            r = Q(j, 300)
            m = -r if r >= 0 else -4*r
            eta = 1-r-m/2
            check(eta >= Q(1, 2048), ("semiclassical", r))
            low_l2 = -Q(3, 2) + m/4 + (-1 + sigma - sigma/4)/2
            critical = 2 + r/2 + low_l2
            square = 3 + low_l2
            check(min(critical, square) >= 3*sigma/8,
                  ("critical powers", r, sigma))
            if r >= -Q(1, 3):
                high_weight = 2-r-1+sigma-m
                check(high_weight >= sigma, ("attraction", r, sigma))
            if r >= -Q(2, 5):
                gain = sigma if r >= 0 else max(sigma, -5*r/2)
                low_mass = 2 + 3*r/2 + low_l2 + (gain-sigma)/2
                high_mass = 2 - 1 + gain - m
                check(min(low_mass, high_mass) >= sigma/8,
                      ("localized mass", r, sigma))
            count += 1
    return count


def main():
    print("Radial moment pairs", shells(22))
    print("Endpoint residual at 128", endpoint())
    print("Noncommuting triangle tests", matrix_slices())
    print("Scale and exponent tests", shell_powers())
    print("PASS")


if __name__ == "__main__":
    main()
