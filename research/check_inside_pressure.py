"""Finite checks for Inside-Pressure.tex. No PDE estimate is formalized."""
from fractions import Fraction as Q
from math import sqrt

import sympy as sp


def check(flag, message):
    if not flag:
        raise ArithmeticError(message)


def simp(a):
    return a.applyfunc(sp.expand_complex)


def bracket(a, b):
    return simp(a*b-b*a)


def test_localization():
    i = sp.I
    v = sp.Matrix([[1, 1, 1, 1], [1, i, -1, -i],
                   [1, -1, 1, -1], [1, -i, -1, i]])/2
    energies = [-3, -1, 1, 4]
    p = simp(v*sp.diag(*energies)*v.H)
    q = simp(v*sp.diag(1, 1, 0, 0)*v.H)
    f = sp.diag(1, 3*i, -1, -3*i)
    u = sp.diag(1, 0, 1, 0)-q
    b = simp((sp.eye(4)-q)*f*q/2)
    check(b != sp.zeros(4) and bracket(b, q) == b, "sign separation")
    x = sp.diag(3, 4, 5, 0)/5
    y = sp.diag(4, 3, 0, 5)/5
    check(x*x+y*y == sp.eye(4), "square partition")
    c = simp(b-x*b*x-y*b*y)
    check(c == simp(x*bracket(x, b)+y*bracket(y, b)), "localization")
    pc = p*b-sum((z*p*b*z+bracket(p, z)*b*z for z in (x, y)), sp.zeros(4))
    check(simp(p*c) == simp(pc), "energy localization")
    absolute = simp(v*sp.diag(*map(abs, energies))*v.H)
    power = sp.expand_complex((c.H*absolute*c).trace())
    limit = sp.expand_complex((c.H*c).trace()*(c.H*p*p*c).trace())
    check(0 < power**2 <= limit, "interpolation")
    for z in (x, y):
        error = bracket(z*b*z, q+u)-z*bracket(b, q)*z
        expanded = bracket(z*b*z, u)+z*b*bracket(z, q)-bracket(q, z)*b*z
        check(simp(error-expanded) == sp.zeros(4), "reference swap")
    # Solve the exact divided trace identity in the energy representation.
    lhs = bracket(b, q)
    rhs = simp(v.H*lhs*v)
    divided = sp.zeros(4)
    for a, ea in enumerate(energies):
        for j, ej in enumerate(energies):
            if ea == ej:
                check(rhs[a, j] == 0, "zero diagonal")
            else:
                divided[a, j] = rhs[a, j]/(ea-ej)
    inverse = simp(v*divided*v.H)
    check(bracket(p, inverse) == lhs, "inversion")
    local_constant = 2*x*x-5*y*y
    direct = sp.expand_complex((local_constant*lhs).trace())
    indirect = sp.expand_complex((bracket(local_constant, p)*inverse).trace())
    check(direct == indirect and direct != 0, "local multiplier")
    return power, direct


def test_angular():
    # Two radii, with independent turning locations. Compare the exact
    # channel weight with the sum of the two one-point majorants.
    maximum = 0.0
    cases = 0
    for m in [16, 32, 64, 128, 256]:
        h = 1/m
        for e, d in [(h, h), (h, sqrt(h)), (h, 1), (sqrt(h), 1)]:
            for x, z in [(1, 1), (1.4, .8), (.85, 1.35)]:
                total = 0.0
                for l in range(3*m+1):
                    centrifugal = h*h*l*(l+1)
                    def speed(radius, band):
                        val = centrifugal/(2*radius**2)-1/radius
                        slope = -centrifugal/radius**3+1/radius**2
                        return max(sqrt(abs(val)), sqrt(band),
                                   (h*abs(slope))**(1/3))
                    vd, ve, vx = speed(z, d), speed(z, e), speed(x, d)
                    ratio = vd/(ve*vx)
                    check(ratio <= (1/ve+1/vx)*(1+1e-14), "radial bound")
                    total += (2*l+1)*ratio
                maximum = max(maximum, total*h*h)
                cases += 1
    check(maximum < 20, "sampled angular sum")
    return cases, maximum


def test_exponents():
    for a in (Q(0), Q(1, 8), Q(1, 2), Q(3, 4), Q(1)):
        for b in (Q(0), a/2, a):
            cost = -Q(1, 2)+a/2-b + 3*b/4+a/4-a
            check(cost == -Q(1, 2)-a/2+(a-b)/4, "dyadic ratio")
        check((-Q(1, 2)-a/2)+(-Q(3, 2)+a/2) == -2, "row pairing")
        check(1-a+2*(-Q(3, 2)+a/2) == -2, "second division")
    return 5


if __name__ == "__main__":
    print("Energy interpolation and divided trace", *test_localization())
    print("Turning-point samples and maximal scaled sum", *test_angular())
    print("Spectral-width exponents", test_exponents())
