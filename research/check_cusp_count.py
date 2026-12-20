"""Finite companion checks for Cusp-Count.tex.

These tests cover the separated scalar resolvent, a finite Parseval
calculation, angular momentum matrices, the count powers and displacement.
They do not establish the PDE estimates or spectral limits.
"""
from fractions import Fraction as Q
from math import log, sqrt

import sympy as sp


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def separated():
    cases = 0
    for m in range(1, 10):
        for j in range(12):
            for ratio in (Q(1), Q(17, 13), Q(3, 2), Q(19, 10), Q(99, 50)):
                b = 2**j * ratio
                for a in (Q(0), Q(1, 8), Q(11, 2), Q(477)):
                    if j >= m:
                        value = Q(0)
                    else:
                        d = Q(3, 2) * 2**j
                        value = sum((d-b)**k/(a+d)**(k+1) for k in range(m))
                        check(abs((d-b)/(a+d)) <= Q(1, 3), "ratio")
                    check(abs(value - 1/(a+b)) <= Q(1, 2**m),
                          ("separable resolvent", m, j, ratio, a))
                    cases += 1
    return cases


def packet_identities():
    # Modulation of the physical envelope cyclically shifts its Fourier
    # coefficients. Use a finite cyclic lattice with arbitrary coefficients.
    tested = 0
    for size in (3, 8, 9, 15, 20):
        f = [Q(1, (1+min(j, size-j))**4) for j in range(size)]
        u = [Q(j*j-2*j+2, j+2) for j in range(size)]
        lhs = sum(sum((f[k]*u[(k-j) % size])**2 for k in range(size))
                  for j in range(size))
        rhs = sum(a*a for a in f)*sum(b*b for b in u)
        check(lhs == rhs, "finite envelope Parseval")
        r1 = sum(((f[k]-f[j])*u[(k-j) % size])**2
                 for k in range(size) for j in range(size))
        r2 = sum(u[m]**2*sum((f[(k+m) % size]-f[k])**2 for k in range(size))
                 for m in range(size))
        check(r1 == r2, "finite multiplier error")
        tested += 1
    return tested


def angular():
    count = 0
    for ell in range(6):
        n = 2*ell+1
        raising = sp.zeros(n)
        for idx, m in enumerate(range(-ell, ell)):
            raising[idx+1, idx] = sp.sqrt((ell-m)*(ell+m+1))
        x = (raising+raising.T)/2
        y = (raising-raising.T)/(2*sp.I)
        z = sp.diag(*range(-ell, ell+1))
        check(x*x+y*y+z*z == ell*(ell+1)*sp.eye(n), "angular Casimir")
        v = sp.Matrix([j+1+sp.I*(n-j) for j in range(n)])
        for a, b, c in ((0, 0, 0), (3, 4, 0), (1, -2, 2)):
            rhs = sum(float((op*v-k*v).norm()**2)
                      for op, k in [(x, a), (y, b), (z, c)])
            lhs = ((sqrt(ell*(ell+1))-sqrt(a*a+b*b+c*c))**2
                   * float(v.norm()**2))
            check(lhs <= rhs*(1+1e-12)+1e-12, "angular square root")
            count += 1
    return count


def balance():
    d = Q(3, 17)
    j = 3-d
    powers = [4-j*Q(3, 2), 8-j*Q(19, 6), 4-j*Q(11, 6),
              5-j*Q(11, 6), -1+4*d, -1, -Q(1, 2)]
    check(max(powers) == -d and powers.count(-d) == 1,
          ("count powers", powers))
    return powers


def root(L, b, beta):
    x = 1.0
    for _ in range(7):
        x -= (2*L*(x-1)+2*x*log(x)-b*x+beta)/(2*L+2*log(x)+2-b)
    return x


def displacement():
    # Test a nonuniform discrete angular measure, independently solving
    # the one-dimensional mean-volume condition.
    bs, wt = [-2.3, -0.4, 0.8, 1.2], [0.1, 0.25, 0.25, 0.4]
    H = sum(b*p for b, p in zip(bs, wt))
    V = sum((b-H)**2*p for b, p in zip(bs, wt))
    results = []
    for L in (30, 60, 120, 240, 480):
        lo, hi = min(bs), max(bs)
        for _ in range(55):
            mid = (lo+hi)/2
            volume = sum(p*root(L, b, mid)**3 for b, p in zip(bs, wt))
            if volume > 1:
                lo = mid
            else:
                hi = mid
        observed = L*((lo+hi)/2-H)
        check(abs(observed-V) < 4/L, "variance displacement")
        results.append(observed)
    return results, V


if __name__ == "__main__":
    print("separated rational resolvent cases", separated())
    print("finite packet lattices", packet_identities())
    print("angular square-root cases", angular())
    print("count exponents", [str(p) for p in balance()])
    print("observed displacement and variance", displacement())
    print("PASS cusp count checks")
