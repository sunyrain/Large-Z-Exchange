"""Exact finite checks for Interface-Stability.tex.

The calculations use rational and Gaussian rational matrices, polynomials
and powers. They do not establish local PDE or semiclassical bounds.
"""
from fractions import Fraction as Q

import sympy as sp


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def lift():
    i = sp.I
    u = sp.Matrix([[1, 1, 1, 1], [1, i, -1, -i],
                   [1, -1, 1, -1], [1, -i, -1, i]])/2
    check(u.H*u == sp.eye(4), "change of basis")
    active = u*sp.diag(0, 1, 1, 0)*u.H
    full = u*sp.diag(1, 0, 0, 0)*u.H
    h = u*sp.diag(-3, 0, 0, 7)*u.H
    q = sp.diag(1, 0, 1, 0)
    gs = []
    for s in [-1, 1]:
        g0 = sp.diag(1, sp.Rational(1, 2), sp.Rational(1, 3), 0)
        g0[1, 2], g0[2, 1] = (2+i*s)/20, (2-i*s)/20
        check(g0.is_positive_semidefinite and
              (sp.eye(4)-g0).is_positive_semidefinite, "Pauli face")
        g = u*g0*u.H
        gs.append(g)
        check((g-full-active*g*active).applyfunc(sp.expand) == sp.zeros(4),
              "common active space")
        check((g*h-h*g).applyfunc(sp.expand) == sp.zeros(4), "stationarity")
        err = q*(sp.eye(4)-g)*q + (sp.eye(4)-q)*g*(sp.eye(4)-q)
        check((err-(g-q)**2-(g-g*g)).applyfunc(sp.expand) == sp.zeros(4),
              "Pauli decomposition")
    check((gs[0]*gs[1]-gs[1]*gs[0]).applyfunc(sp.expand) != sp.zeros(4),
          "noncommuting minima")
    return len(gs)


def transfer():
    i = sp.I
    phi = sp.Matrix([[2, i], [-i, 1]])/3
    f = sp.diag(3, -4)
    mask = sp.diag(0, 1, 1, 1, 0, 1, 1, 1)
    t = sp.diag(3, -1, 4, 1, 5, -9, 2, 6)
    v = sp.Matrix([1, i, 2, -1, -2, 3*i, -i, 3])
    g = v*v.H/((v.H*v)[0])
    scalar = sp.zeros(2)
    clipped = sp.zeros(2)
    total = 0
    error_only = 0
    for j in range(2):
        def wave(p):
            x = sp.Matrix([i**(p*k) for k in range(4)])/2
            return mask*sp.kronecker_product(x, phi)
        a, b = wave(j), i*wave(j+2)
        scalar += (-1)**j*(a.H*t*b)
        clipped += (-1)**j*(a.H*b)
        ga, gb = g*a, g*b
        ta, tb = t*a-a*f, t*b-b*f
        raw = (ga.H*t*b-(t*a).H*gb).trace()
        modified = (ga.H*tb-ta.H*gb).trace()
        check(sp.expand(raw-modified) == 0, "angular insertion")
        total += (-1)**j*raw
        error_only += (-1)**j*((ga-a).H*tb-ta.H*gb).trace()
    check(scalar == clipped == sp.zeros(2), "common products")
    check(sp.expand(total) != 0 and sp.expand(total-error_only) == 0,
          "summed response")
    return sp.expand(total)


def angular():
    z = sp.Symbol("z", real=True)
    values = []
    for ell in [1, 2, 4, 8, 12, 16]:
        weights = [1-sp.Rational(l, ell) for l in range(ell+1)]
        # Integrating a zonal kernel over both endpoints leaves
        # 1/2 * (2-2z) dz after the addition formula constants.
        kernel = sum((2*l+1)*weights[l]*sp.legendre(l, z)
                     for l in range(ell))
        mass = sp.Poly((1-z)*kernel**2, z).integrate()
        moment = mass.eval(1)-mass.eval(-1)
        diff = 2*sum((l+1)*(weights[l+1]-weights[l])**2
                     for l in range(ell))
        check(moment == diff == 1+sp.Rational(1, ell), "angular moment")
        values.append(moment)
    return values


def denominator():
    # The common momentum transfer is k. Multiplying by the energy
    # denominator makes opposite signed marginals vanish exactly.
    k, v, l = sp.symbols("k v l", nonzero=True)
    gaps = []
    for p in [k/4, 3*k/4]:
        q = p+k
        em, ep = p**2/2+v+l, q**2/2+v+l
        gaps.append(sp.expand(ep-em))
    check(sp.expand(sum(gaps)-2*k**2) == 0, "witness coefficient")
    kernel = [gaps[0], -gaps[1]]
    check(sum(x/y for x, y in zip(kernel, gaps)) == 0, "zero marginal")
    check(sp.expand(sum(kernel)) != 0, "nontrivial matrix test")
    return gaps


def jet():
    # Directly substitute polynomial amplitudes into the Taylor model
    # of the radial scalar equation, through third order in h.
    h, p, t, v = sp.symbols("h p t v", real=True)
    phase = sp.exp(sp.I*t*(p*p/2+v))
    coeffs = [0, sp.Integer(2), sp.Integer(-3), sp.Integer(5)]
    data = [1+p+p**3]
    for j in range(1, 4):
        rhs = sum(coeffs[n]*sp.I**n*sp.diff(phase*data[j-n], p, n)
                  for n in range(1, j+1))
        rhs = sp.expand((sp.I*rhs/phase).cancel())
        data.append(sp.integrate(rhs, (t, 0, t)))
        check(data[j].subs(t, 0) == 0, "zero initial polynomial")
    field = phase*sum(h**j*x for j, x in enumerate(data))
    applied = (p*p/2+v)*field + sum(
        h**n*coeffs[n]*sp.I**n*sp.diff(field, p, n) for n in range(1, 4))
    residual = sp.expand(((sp.diff(field, t)-sp.I*applied)/phase).cancel())
    check(all(residual.coeff(h, j) == 0 for j in range(4))
          and residual.coeff(h, 4) != 0, "spectral expansion order")
    return [sp.degree(x, t) for x in data]


def exponents():
    l, width, theta = -Q(15, 16), -Q(1, 128), Q(9, 16)
    check(1+l+width/2 == Q(15, 256), "angular regime")
    check(2*l+theta == -Q(21, 16) < -1, "response scale")
    check(2*l+2*theta == -Q(3, 4) > -1, "excess scale")
    return [1+l+width/2, 2*l+theta, 2*l+2*theta]


if __name__ == "__main__":
    print("Noncommuting contractions", lift())
    print("Masked complex response", transfer())
    print("Angular second moments", angular())
    print("Two energy gaps", denominator())
    print("Evolution polynomial degrees", jet())
    print("Width, response, excess powers", *exponents())
