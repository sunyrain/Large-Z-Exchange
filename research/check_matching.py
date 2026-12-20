"""Finite tests for Matched-Transition.tex. Requires SymPy and mpmath.

The volume probabilities and differential operators are checked exactly.
The numerical angular integral uses a separate model with constant spatial
density and a nonconstant linear angular cutoff.
"""
from itertools import combinations, product
from random import Random

import mpmath as mp
import sympy as sp


def require(condition, label):
    if not condition:
        raise ValueError(label)


def selection_checks():
    rng = Random(713)
    cases = 0
    for n, m in [(3, 5), (4, 6), (5, 6)]:
        a = sp.Matrix(n, m, lambda i, j: rng.randrange(-3, 4)+sp.I*rng.randrange(-2, 3))
        a[:, m-1] = a[:, 0]+a[:, 1]
        gram = (a*a.H).applyfunc(sp.expand)
        coeff = gram.charpoly().all_coeffs()
        require(gram.rank() == n, "test rank")
        for k in range(1, n):
            total = sp.S.Zero
            error = sp.S.Zero
            for subset in combinations(range(m), k):
                cols = a[:, subset]
                g = (cols.H*cols).applyfunc(sp.expand)
                volume = sp.expand(g.det())
                if not volume:
                    continue
                residual = (sp.eye(n)-cols*g.inv(method="DM")*cols.H).applyfunc(sp.expand)
                direct = sp.expand((residual*(a*a.H).applyfunc(sp.expand)).trace())
                total += volume
                error += direct*volume
            require(total == (-1)**k*coeff[k], ("volume sum", n, k))
            require(error == (k+1)*(-1)**(k+1)*coeff[k+1], ("selection", n, k))
            cases += 1
    return cases


def joint_operators():
    # Construct the two differential expressions on ordinary monomials.
    # The linear combination separates all predicted joint eigenvalues.
    coords = sp.symbols("x y z")
    powers = sorted([p for p in product(range(7), repeat=3) if sum(p) <= 6],
                    key=lambda p: (sum(p), p))
    rows = {p: i for i, p in enumerate(powers)}
    n = len(powers)
    bb = sp.zeros(n)
    cc = sp.zeros(n)
    R = sp.Rational(5, 3)

    def rotation(g, i, j):
        return coords[i]*sp.diff(g, coords[j])-coords[j]*sp.diff(g, coords[i])

    for col, p in enumerate(powers):
        v = sp.prod(x**q for x, q in zip(coords, p))
        bv = -sum(sp.diff(sum((R**2*int(i == j)-x*y)*sp.diff(v, y)
                              for j, y in enumerate(coords)), x)
                  for i, x in enumerate(coords))
        cv = -sum(rotation(rotation(v, i, j), i, j)
                  for i, j in combinations(range(3), 2))
        for mat, expr in [(bb, bv), (cc, cv)]:
            for ix, c in sp.Poly(expr, *coords).as_dict().items():
                mat[rows[ix], col] = c
    require(bb*cc == cc*bb, "commuting polynomial operators")
    actual = (100*bb+cc).charpoly()
    x = actual.gen
    expected = sp.prod((x-(100*q*(q+3)+ell*(ell+1)))**(2*ell+1)
                       for q in range(7) for ell in range(q, -1, -2))
    require(sp.Poly(expected, x).all_coeffs() == actual.all_coeffs(),
            "joint multiplicities")
    return n


def angular_test(t):
    mp.mp.dps = 52
    pi = mp.pi
    b0, b1 = mp.mpf(3)/5, -mp.mpf(11)/10
    mean = b0+2*b1/3

    # Use z=sin(phi) and the relative cylindrical radius a. At a fixed
    # angle, the full radial count integrates to the cube of the larger
    # of the contact and occupation radii. Solve the displaced angular
    # condition exactly for B(a)=b0+b1*a in this model.
    def finite(delta):
        def section(a):
            r = (1+delta*b0/2)/(1-delta*b1*a/2)
            c = min(1, r*t**mp.mpf("0.25"))
            cutoff = mp.acos(c)
            integral = mp.sin(cutoff)-mp.sin(cutoff)**3/3
            return a*(integral/t**mp.mpf("0.75")+(pi/2-cutoff)*r**3)
        return 4*mp.quad(section, [0, 1])/pi

    eps = mp.mpf("1e-10")
    slope = (finite(eps)-finite(-eps))/(2*eps)
    prediction = mp.mpf("1.5")*mean*(1-2*mp.acos(min(1, t**mp.mpf("0.25")))/pi)
    require(abs(prediction-slope) < mp.mpf("1e-17"), ("angular coefficient", t))
    return mp.nstr(slope, 10)


def scales():
    t, p, R, d, delta, H, beta = sp.symbols("t p R d delta H beta", positive=True)
    x, y = sp.symbols("x y")
    edge = 48*sp.pi*R**3*(2*beta-H)
    count_shift = d*delta*edge/(6*32*sp.pi*R**3)+d*delta*H/4
    require(sp.simplify(count_shift-d*delta*2*beta/4) == 0, "edge coefficient")
    require(sp.simplify(sp.diff((4*sp.pi*p/t)**sp.Rational(3, 4), t)
                        +3/(4*t)*(4*sp.pi*p/t)**sp.Rational(3, 4)) == 0,
            "phase derivative")
    require(sp.simplify(y*(-3*x/(2*y))+3*x/2) == 0, "inverse coefficient")
    require(sp.Rational(8, 3)-10*sp.Rational(3, 2) < -10, "nuclear error")
    require(-sp.Rational(1, 2)+3*sp.Rational(1, 16) < 0, "packet loss")


if __name__ == "__main__":
    print("exact selection identities", selection_checks())
    print("joint polynomial dimension", joint_operators())
    print("angular slopes", [angular_test(mp.mpf(t)) for t in ("0.04", "0.25", "0.81", "2")])
    scales()
    print("PASS matching checks")
