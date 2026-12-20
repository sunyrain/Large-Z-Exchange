"""Checks for Critical-Transfer.tex, including the moving-disk cutoff.

The model Fourier and quadrature calculations are finite diagnostics.
"""
from fractions import Fraction as Q
import math

import mpmath as mp
import sympy as sp


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def response(k, r):
    z = r/(2*k)
    correction = 0 if z == 1 else (1-z*z)/(2*z)*mp.log(abs((1+z)/(1-z)))
    return k*(1+correction)/(2*mp.pi**2)


def transverse_measure():
    x, y, k, r = sp.symbols("x y k r", positive=True)
    u = (x-y)/r-r/2
    v = y+k*k/2-u*u/2
    expanded = k*k/2+(x+y)/2-r*r/8-(x-y)**2/(2*r*r)
    check(sp.simplify(v-expanded) == 0, "clipped transverse energy")
    check(sp.simplify(sp.diff(expanded, r)+r/4-(x-y)**2/r**3) == 0,
          "endpoint speed")
    # The exact roots in r occur at the sum and difference of radii.
    for sign in [-1, 1]:
        a, b = sp.symbols("a b", positive=True)
        root = expanded.subs({x: (a*a-k*k)/2, y: (b*b-k*k)/2, r: a+sign*b})
        check(sp.simplify(root) == 0, "sphere boundary")
    return True


def endpoint():
    mp.mp.dps = 60
    errors = []
    near = []
    for k in (mp.mpf("0.5"), mp.mpf("1.75")):
        for slope in [0, -1, 1]:
            for jump in [mp.mpf("1e-4"), mp.mpf("1e-10"), mp.mpf("1e-18")]:
                z = 1+slope*jump
                r = 2*k*z
                # Direct crescent slicing, with continuous endpoint value.
                def section(u):
                    if r == 2*k:
                        return (k-u)/r
                    if r < 2*k and u <= k-r:
                        return mp.mpf(2)
                    return (k*k-u*u)/(r*(u+r/2))
                cuts = [-r/2, k-r, k] if r < 2*k else [-k, k]
                area = mp.quad(section, cuts)/(2*mp.pi**2)
                exact = response(k, r)
                errors.append(abs(area/exact-1))
                check(exact > 0, "response positive")
                if slope and jump == mp.mpf("1e-18"):
                    near.append(abs(exact/response(k, 2*k)-1))
    check(max(errors) < mp.mpf("1e-43"), "critical profile")
    check(max(near) < mp.mpf("1e-15"), "continuity sample")
    return len(errors), mp.nstr(max(errors), 6), mp.nstr(max(near), 6)


def disk_clipping():
    # lambda = d s cos(a), mu = -d s sin(a). The Jacobian
    # d^2 s cancels the radial singularity of the energy quotient.
    n = 100
    d = 0.02
    masses = []
    derivative_margin = 1.0
    for r in [1.9, 1.98, 1.99, 2.0, 2.01, 2.02, 2.1]:
        mass = 0.0
        for i in range(n):
            angle = math.pi*(i+0.5)/(2*n)
            c, s = math.cos(angle), math.sin(angle)
            for j in range(n):
                rho = d*(j+0.5)/n
                x, y = rho*c, -rho*s
                transverse = 0.5+(x+y)/2-r*r/8-(x-y)**2/(2*r*r)
                margin = r/4-(x-y)**2/r**3
                derivative_margin = min(margin, derivative_margin)
                if transverse >= 0:
                    mass += math.pi/(n*n*(c+s))
        masses.append(mass)
    check(all(x >= y for x, y in zip(masses, masses[1:])), "moving endpoint")
    check(masses[2] > masses[3] > masses[4] > 0, "interior clipping")
    check(masses[-2] == masses[-1] == 0, "beyond the last crossing")
    check(abs(masses[0]-2*math.sqrt(2)*math.asinh(1)) < 0.001,
          "full disk normalization")
    check(masses[-1] == 0 and derivative_margin > 0.47, "disk clipping")
    return [round(x, 6) for x in masses], derivative_margin


def exponents():
    for m in range(1, 21):
        a = Q(m, 21)
        check(Q(1, 2)-a >= -a/2, "potential term")
        d = Q(1, 2**m)
        for j in range(22):
            z = Q(2**j)
            check((z+z*z)/((1+z)*(1+d*z)**2) <= 1/d, "boundary term")
    width, angular, angle = -Q(1, 128), -Q(15, 16), Q(9, 16)
    check(2*angular+angle == -Q(21, 16), "one-spin signal")
    check(1+angular+width/2 == Q(15, 256), "cutoff margin")
    return 440


if __name__ == "__main__":
    print("Transverse roots verified", transverse_measure())
    print("Crescent tests, relative error, distance to endpoint", *endpoint())
    print("Scaled disk masses and minimum speed", *disk_clipping())
    print("Boundary phase samples", exponents())
