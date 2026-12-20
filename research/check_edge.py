"""Independent finite checks for Edge-Profile.tex. Requires SymPy, mpmath.

The coefficient enclosure uses rational arithmetic only. The sampled
density and infinite-moment calculations below are high-precision
diagnostics, not proofs of the limiting variational problem.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import factorial

import mpmath as mp
import sympy as sp


def require(ok, label):
    if not ok:
        raise ValueError(label)


def atan_reciprocal(n, terms=30):
    series = [Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(terms+1)]
    return sorted((sum(series[:-1]), sum(series)))


def log_bounds(x, terms=48):
    require(x >= 1, "log domain")
    y = (x-1)/(x+1)
    lo = 2*sum(y**(2*j+1)/(2*j+1) for j in range(terms))
    return lo, lo+2*y**(2*terms+1)/((2*terms+1)*(1-y*y))


def partial_cosine(p, k):
    return sum((-1)**j*(2*p)**(2*j)/(2*j*factorial(2*j))
               for j in range(1, k+1))


def constant_enclosure():
    # Machin's identity has the correct quadrant: tan(4 atan(1/5))=120/119.
    a, b = atan_reciprocal(5)
    c, d = atan_reciprocal(239)
    scale = 10**35
    lpi = Q(((16*a-4*d)*scale).__floor__(), scale)
    upi = Q(((16*b-4*c)*scale).__ceil__(), scale)
    # The integral from 0 to p of (cos(2v)-1)/v decreases in p.
    lo_int, hi_int = partial_cosine(upi, 29), partial_cosine(lpi, 28)
    low2, high2 = log_bounds(Q(2))
    low = Q(5, 2)-high2+(log_bounds(lpi/2)[0]+lo_int)/3
    high = Q(5, 2)-low2+(log_bounds(upi/2)[1]+hi_int)/3
    require(Q("1.1448292568507") < low < high < Q("1.1448292568509"),
            "constant interval")
    diff = low-log_bounds(upi)[1], high-log_bounds(lpi)[0]
    require(Q("0.0000993") < diff[0] < diff[1] < Q("0.0000995"), "log pi gap")
    return float(low), float(diff[0])


def exact_factors():
    R = sp.Rational(4, 3)
    checked = 0
    for ell in range(1, 8):
        ns = list(range(ell+1, ell+8))
        nodes = [sp.Rational(ell**2, n*n) for n in ns]
        masses = [sp.Rational(ell**2, n**3) *
                  sp.prod(1-sp.Rational(i*i, n*n) for i in range(1, ell+1))
                  for n in ns]
        previous_gram = previous_D = sp.S.One
        for j in range(5):
            k = j+1
            w = ell+2*j
            gram = sp.Matrix(k, k, lambda i, h:
                             R**(2*ell+3+2*i+2*h)/(2*ell+3+2*i+2*h)).det()
            D = sum(sp.prod(masses[p] for p in idx) *
                    sp.prod((nodes[i]-nodes[h])**2
                            for i, h in combinations(idx, 2))
                    for idx in combinations(range(len(ns)), k))
            moment = sp.Matrix(k, k, lambda i, h:
                               sum(weight*x**(i+h)
                                   for weight, x in zip(masses, nodes))).det()
            require(D == moment, ("energy volume", ell, j))
            aa = sp.prod(sp.Rational(1, 2*h*(2*ell+2*h+1))
                         for h in range(1, j+1))
            cc = sp.Rational(2**(ell+1), factorial(2*ell+1))
            direct = ((cc*aa)**2*(gram/previous_gram) *
                      D/previous_D/ell**(4*j+2))
            formula = sp.pi*R**(2*w+3)*(D/previous_D) / (
                2**(2*w)*(2*w+3)*factorial(ell)**2 *
                sp.gamma(sp.Rational(2*w+3, 2))**2*ell**(4*j+2))
            require(sp.simplify(direct-formula) == 0, ("factorization", ell, j))
            previous_gram, previous_D = gram, D
            checked += 1
    return checked


def density_checks():
    mp.mp.dps = 54
    pi = mp.pi
    for ratio in [1, 9, 25, 53, 78, 99]:
        x = mp.mpf(ratio)/100

        def integral_cap(v):
            y = x+(1-x)*mp.sin(v)**2
            z = mp.sqrt(1-x)*mp.cos(v)
            return (1/y+z*mp.asin(z)/y**mp.mpf("1.5"))/(pi*mp.sqrt(x))

        cap = mp.quad(integral_cap, [0, pi/2])
        target = 1/(2*x**mp.mpf("1.5"))
        require(abs(cap-target) < mp.mpf("1e-42"), ("node cap", x))

        # Substitute y=x*(1-v^2) in the lower branch. The hypergeometric
        # series evaluates the derivative of (arcsin(sqrt(y))/sqrt(y)-1)/2.
        def slope(v):
            return mp.hyp2f1(mp.mpf("1.5"), mp.mpf("1.5"),
                             mp.mpf("2.5"), x*(1-v*v))/3

        first = mp.quad(slope, [0, 1])
        external = mp.quad(lambda t: t*t/(1-x*t*t), [0, 1])
        require(abs(first-external) < mp.mpf("1e-42"), ("potential", x))
    return 6


def slope_limit(tau):
    theta = mp.findroot(lambda z: z/mp.sin(z)-1-2*tau,
                       (mp.mpf("0.2"), mp.mpf("3.0")), solver="bisect",
                       maxsteps=300)

    def integrand(z):
        s = mp.sin(z)
        return mp.log(s*s/4)*(s-z*mp.cos(z))/(s*s)
    return mp.quad(integrand, [0, theta])


def slope_estimate(ell, degree, direct=0):
    # Reconstruct moments of the full measure by Hurwitz zeta values.
    # Squared monic norms are Cholesky diagonal entries squared.
    coeff = [1]
    for n in range(1, ell+1):
        coeff = [a-n*n*b for a, b in zip(coeff+[0], [0]+coeff)]
    zeta = [mp.zeta(3+2*i, ell+direct+1) for i in range(ell+2*degree+1)]
    moments = [ell**(2+2*j)*mp.fsum(c*zeta[i+j] for i, c in enumerate(coeff))
               for j in range(2*degree+1)]
    for n in range(ell+1, ell+direct+1):
        x = (mp.mpf(ell)/n)**2
        w = x/n*mp.fprod(1-(mp.mpf(i)/n)**2 for i in range(1, ell+1))
        for j in range(2*degree+1):
            moments[j] += w
            w *= x
    hankel = mp.matrix([[moments[i+j] for j in range(degree+1)]
                        for i in range(degree+1)])
    return 2*mp.log(mp.cholesky(hankel)[degree, degree])/ell


def slope_checks():
    for n, d in [(1, 4), (1, 2)]:
        mp.mp.dps = 54
        tau = mp.mpf(n)/d
        target = slope_limit(tau)
        mp.mp.dps = 320
        values = [slope_estimate(ell, ell*n//d) for ell in (8, 16, 32, 64)]
        mp.mp.dps = 255
        alternate = slope_estimate(64, 64*n//d, direct=192)
        print("split validation", mp.nstr(alternate, 15), mp.nstr(abs(alternate-values[-1]), 6))
        require(abs(alternate-values[-1]) < mp.mpf("1e-15"), "split moment calculation")
        errors = [abs(value-target) for value in values]
        require(errors[-1] < errors[0] and errors[-1] < mp.mpf("0.15"),
                ("slope diagnostic", tau, errors))
        print("slope tau", mp.nstr(tau, 5),
              "ell=8,16,32,64", [mp.nstr(y, 10) for y in values],
              "limit", mp.nstr(target, 10))


if __name__ == "__main__":
    h, gap = constant_enclosure()
    print("rational enclosure for H_1", h, "excess over log(pi)", gap)
    print("exact channel factors", exact_factors())
    print("capacity and potential tests", density_checks())
    slope_checks()
    print("PASS edge checks")
