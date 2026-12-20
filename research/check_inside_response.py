"""Finite algebra, phase quadrature and density-response normalizations.

This file does not prove the semiclassical window or PDE estimates.
"""
from fractions import Fraction as Q
import cmath
import math

import mpmath as mp
import sympy as sp


def check(flag, message):
    if not flag:
        raise ArithmeticError(message)


def response():
    """Integrate over the particle-hole crescent, without singular PV terms."""
    mp.mp.dps = 58
    errors = []
    for k in [mp.mpf("0.5"), mp.mpf("1.75")]:
        for z in [mp.mpf("1e-7"), mp.mpf("0.1"), mp.mpf("0.4"),
                  mp.mpf("0.5"), mp.mpf("0.875"), 1-mp.mpf("1e-7")]:
            r = 2*k*z
            # u is the incoming component parallel to the transfer.
            # At fixed u the allowed transverse area divided by the
            # energy gap is pi times this function.
            def area(u):
                if u <= k-r:
                    return mp.mpf(2)
                return (k*k-u*u)/(r*(u+r/2))
            crescent = 4*mp.pi*mp.quad(area, [-r/2, k-r, k])/(2*mp.pi)**3
            # Independent principal value after subtracting the pole.
            numerator = k*k-r*r/4
            pv = mp.quad(lambda u: r/2-u, [-k, k])
            pv += numerator*mp.log((k+r/2)/(k-r/2))
            pv /= 2*mp.pi**2*r
            closed = k/(2*mp.pi**2)*(1+(1-z*z)/(2*z)*mp.log((1+z)/(1-z)))
            check(closed > 0, "response sign")
            errors.append(max(abs(pv/closed-1), abs(crescent/closed-1)))
    check(max(errors) < mp.mpf("1e-45"), "response constant")
    return len(errors), mp.nstr(max(errors), 5)


def angular():
    """Compare the magnetic sum with an analytic oscillatory integral."""
    mp.mp.dps = 50
    values = []
    for scale in [16, 32, 64, 128, 256, 512]:
        h = 1/scale
        for z in [1.0, 1/math.sqrt(h), 0.3/h]:
            # w = L^2. The test polynomial is w^4 (1-w)^4.
            exact = {}
            iz = mp.j*z
            exact[0] = (mp.exp(iz)-1)/iz
            for m in range(1, 9):
                exact[m] = (mp.exp(iz)-m*exact[m-1])/iz
            target = sum((-1)**j*math.comb(4, j)*exact[4+j] for j in range(5))
            approximation = 0j
            for l in range(scale):
                w = h*h*l*(l+1)
                approximation += (h*h*(2*l+1)*w**4*(1-w)**4
                                  * cmath.exp(1j*z*w))
            values.append(float(abs(approximation-target))/(h*(1+z)))
    check(max(values) < 0.01, "magnetic quadrature sample")
    return len(values), f"{max(values):.5g}"


def energy_variables():
    k, u, v, r, h, l, p = sp.symbols("k u v r h l p", positive=True)
    incoming = u*u/2+v-k*k/2
    outgoing = (u+r)**2/2+v-k*k/2
    determinant = sp.Matrix([outgoing, incoming]).jacobian([u, v]).det()
    check(sp.simplify(determinant-r) == 0, "energy Jacobian")
    at_crossing = {u: -r/2, v: k*k/2-r*r/8}
    for energy in (incoming, outgoing):
        check(sp.simplify(energy.subs(at_crossing)) == 0, "intersection")
    before = 2/(4*sp.pi*p**2)*(2*l/h**2)*h/(2*sp.pi*h)**2
    after = 2/((2*sp.pi*h)**3)*(2*sp.pi*l/p**2)/(2*sp.pi)
    check(sp.cancel(before-after) == 0, "normalization")
    # In an opposite-sign energy quadrant, radial scaling cancels
    # the only singular factor. Both quadrants are included.
    value = 2*mp.quad(lambda x: 1/(mp.cos(x)+mp.sin(x)), [0, mp.pi/2])
    expected = 2*mp.sqrt(2)*mp.asinh(1)
    check(abs(value-expected) < mp.mpf("1e-40"), "disk integral")
    return determinant, mp.nstr(value, 12)


def phase_errors():
    # Explicit finite samples in the two phase estimates.
    samples = 0
    for i in range(1, 19):
        d = Q(1, 2**i)
        for j in range(0, 20):
            z = Q(2**j)
            check(d*(z+z*z)/(1+d*z)**3 <= 1/d, "equal sign freeze")
            check((z+z*z)/(1+z)**3 <= 1, "opposite sign integration")
            check(d*(1+z)/(1+d*z)**2 <= 1, "magnetic Riemann error")
            samples += 1
    return samples


if __name__ == "__main__":
    print("Interior crescent, PV and closed form", *response())
    print("Angular sums and maximum rescaled error", *angular())
    print("Jacobian and opposite-quadrant unit-disk mass", *energy_variables())
    print("Dyadic phase checks", phase_errors())
