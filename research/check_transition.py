"""Checks for Transition-Weyl.tex using SymPy and mpmath.

Exact checks cover the radial determinant normalization, polynomial
operator, cross sections and endpoint coefficients. Independent
high-precision checks use hydrogen Laguerre functions directly.
No test assumes or verifies the spectral limit for a physical atom.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb

import mpmath as mp
import sympy as sp


def require(condition, label):
    if not condition:
        raise ValueError(label)


def determinant_constants():
    # Compare the recursion in the manuscript with the free radial ODE,
    # expanded at zero energy and divided by the energy Vandermonde.
    tested = 0
    for ell in range(10):
        a = ell+1
        old_c = sp.S.One
        for k in range(1, 7):
            e = [sp.Rational(-1, 2*n*n) for n in range(a, a+k)]
            vand = sp.prod(-2*(e[j]-e[i]) for i, j in combinations(range(k), 2))
            coeff = sp.Matrix(k, k, lambda i, j:
                              (-2*e[j])**i/sp.prod(2*q*(2*a+2*q-1)
                                                    for q in range(1, i+1)))
            old_c /= sp.prod(2*j*(2*a+2*j-1) for j in range(1, k))
            require(coeff.det() == old_c*vand, ("free determinant", a, k))
            tested += 1
    return tested


def coulomb_polynomial(a, n):
    # The finite Kummer polynomial, with the r^a exp(-r/n) removed.
    return [(-1)**q*mp.binomial(n-a, q)*(mp.mpf(2)/n)**q/mp.rf(2*a, q)
            for q in range(n-a+1)]


def radial_checks():
    mp.mp.dps = 140
    R = mp.mpf(3)/2
    largest = mp.mpf(0)
    smallest = mp.mpf(1)
    tested = 0
    for ell, k in product([3, 6, 10, 16], [2, 4, 6]):
        a = ell+1
        ns = [a+2*j for j in range(k)]
        poly = [coulomb_polynomial(a, n) for n in ns]
        energy = [-1/(mp.mpf(2)*n*n) for n in ns]

        def regular(j, r):
            return mp.exp(-r/ns[j])*mp.polyval(poly[j][::-1], r)

        # -log F(R) equals the variation here. The solution is positive
        # throughout the test interval by the absolute polynomial bound.
        for j in range(k):
            require(sum(abs(v)*R**q for q, v in enumerate(poly[j]) if q) < 1,
                    ("positive Kummer factor", a, k, j))
        variation = -sum(mp.log(regular(j, R)) for j in range(k))
        factor = mp.fprod(-2*(energy[j]-energy[i])
                          for i, j in combinations(range(k), 2))
        c = mp.fprod(mp.mpf(1)/(2*j*(2*a+2*j-1))
                     for i in range(2, k+1) for j in range(1, i))
        for power in [1, 2, 3]:
            radii = [R*(mp.mpf(i)/k)**power for i in range(1, k+1)]
            vals = mp.matrix([[regular(j, r) for j in range(k)] for r in radii])
            vand = mp.fprod(radii[j]**2-radii[i]**2
                            for i, j in combinations(range(k), 2))
            ratio = mp.det(vals)/(factor*c*vand)
            require(mp.exp(-2*variation) < ratio < mp.exp(2*variation),
                    ("interlacing", a, k, power))
            largest = max(largest, abs(mp.log(ratio))/(2*variation))
            tested += 1

        # Gram integrals of monomials times exponentials are evaluated
        # independently via incomplete gamma functions.
        @lru_cache(maxsize=None)
        def moment(q, ni, nj):
            b = (mp.mpf(1)/ni if ni else 0)+(mp.mpf(1)/nj if nj else 0)
            if b == 0:
                return R**(q+1)/(q+1)
            return mp.gammainc(q+1, 0, b*R)/b**(q+1)

        bound = mp.matrix(k)
        plain = mp.matrix(k)
        mixed = mp.matrix(k)
        for i, j in product(range(k), repeat=2):
            plain[i, j] = moment(2*a+2*i+2*j, 0, 0)
            mixed[i, j] = sum(v*moment(2*a+q+2*j, ns[i], 0)
                              for q, v in enumerate(poly[i]))
            bound[i, j] = sum(v*w*moment(2*a+p+q, ns[i], ns[j])
                              for p, v in enumerate(poly[i])
                              for q, w in enumerate(poly[j]))
        overlap = abs(mp.det(mixed))/mp.sqrt(mp.det(bound)*mp.det(plain))
        principal = bound**-1*mixed*plain**-1*mixed.T
        hs2 = 2*(k-sum(principal[i, i] for i in range(k)))
        require(mp.exp(-4*variation) < overlap < 1, ("angle", a, k))
        require(0 < hs2 <= -4*mp.log(overlap), ("HS bound", a, k))
        smallest = min(smallest, overlap)
    return tested, mp.nstr(largest, 8), mp.nstr(smallest, 12)


def ball_checks():
    for m in range(100):
        dimension = sum((2*ell+1)*((m-ell)//2+1) for ell in range(m+1))
        require(dimension == comb(m+3, 3), ("dimension", m))
    coords = sp.symbols("x y z")
    radius = sp.Rational(3, 2)
    exponents = [a for a in product(range(6), repeat=3) if sum(a) <= 5]
    columns = []
    for a in exponents:
        v = sp.prod(x**i for x, i in zip(coords, a))
        grad = [sp.diff(v, x) for x in coords]
        bv = -sum(sp.diff(sum((radius**2*int(i == j)-x*y)*grad[j]
                              for j, y in enumerate(coords)), x)
                  for i, x in enumerate(coords))
        image = sp.Poly(sp.expand(bv), *coords).as_dict()
        n = sum(a)
        require(image.get(a, 0) == n*(n+3), ("degree", a))
        require(all(sum(b) == n-2 or b == a for b in image), ("triangular", a))
        columns.append(image)

    @lru_cache(maxsize=None)
    def moment(a):
        if any(t % 2 for t in a):
            return sp.S.Zero
        return 3*radius**sum(a)*sp.prod(sp.factorial2(t-1) for t in a) / \
            sp.factorial2(sum(a)+3)

    def pair(a, column):
        return sum(c*moment(tuple(i+j for i, j in zip(a, b)))
                   for b, c in column.items())

    for i, j in combinations(range(len(columns)), 2):
        require(pair(exponents[i], columns[j]) == pair(exponents[j], columns[i]),
                ("symmetric", i, j))
    return len(columns)


def endpoint_checks():
    x, R, r, u, e, c = sp.symbols("x R r u e c", positive=True)
    pi = sp.pi
    # Integrate the principal radial frequencies and the lost mass.
    lower = sp.integrate(r**2*(4*pi/r**4)**2, (r, c**(-sp.S.Half), sp.oo))
    require(sp.simplify(lower/(2*pi)**3 - 2*c**sp.Rational(5, 2)/(5*pi)) == 0,
            "edge occupation integral")
    cross = sp.integrate(1/sp.sqrt(1-x**2), (x, -1, 1))
    require(sp.simplify(4*pi*pi*cross/(4*pi**3)) == 1, "removed volume")
    contact_edge = 3/(pi*R**3)*sp.integrate(r**2*(e-2*r), (r, 0, e/2))
    require(sp.simplify(contact_edge-e**4/(32*pi*R**3)) == 0, "upper edge")
    fine_edge = sp.integrate(c**(-sp.S.Half)-c*u**3, (c, 0, 1/u**2))/(pi*R)
    require(sp.simplify(fine_edge-3/(2*pi*R*u)) == 0, "lower edge")

    # For the model p(r)=exp(-2r) on R=1, integrate over the cosine
    # of the polar angle first and compare with the upper-edge formula.
    mp.mp.dps = 50
    edge = mp.mpf("0.00001")
    end = -mp.log(1-edge)/2

    def angular(r):
        u3 = mp.exp(-mp.mpf("1.5")*r)/(1-edge)**mp.mpf("0.75")
        active = max(0, 1-mp.sqrt(1-edge)*mp.exp(r))
        cut = min(1, mp.sqrt(active)/r) if r else 1
        return r*r*cut*(u3-1/mp.sqrt(1-(r*cut)**2))

    ratio = 128*mp.quad(angular, [0, end*(1-2*edge), end])/edge**4
    require(abs(ratio-1) < 10*edge, "numerical edge")
    return mp.nstr(ratio, 12)


if __name__ == "__main__":
    print("exact determinant normalizations", determinant_constants())
    count, budget, overlap = radial_checks()
    print("hydrogen determinant tests", count,
          "largest fraction of log bound", budget, "least overlap", overlap)
    print("exact polynomial columns", ball_checks(), "dimension tests", 100)
    print("model upper-edge ratio", endpoint_checks())
    print("PASS transition checks")
