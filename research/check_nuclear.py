"""Finite exact tests for Nuclear-State.tex.

The continuum limit, the operator bounds and their applicability to atoms
are questions about the written proof. All decisions below use integers,
rationals, or symbolic identities, including the fermionic phases.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod

from sympy import (Function, Matrix, Rational, Symbol, diff, expand, eye,
                   simplify, sqrt, symbols, zeros)

from check_blocks import require


def members(mask):
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def subsets(mask):
    sub = mask
    while True:
        yield sub
        if not sub:
            return
        sub = (sub-1) & mask


def phase(n):
    return -1 if n & 1 else 1


def shuffle(a, b):
    """Order increasing a followed by increasing b into their union."""
    require(not a & b, "disjoint shuffle")
    return phase(sum((b & ((1 << i)-1)).bit_count() for i in members(a)))


def action(state, ops, create):
    """Act on an exterior basis vector, annihilations in increasing order."""
    label, sign = state
    indices = members(ops)
    if create:
        indices.reverse()
    for i in indices:
        bit = 1 << i
        if bool(label & bit) == create:
            return 0, 0
        sign *= phase((label & (bit-1)).bit_count())
        label ^= bit
    return label, sign


def normal_order(n):
    count = 0
    for i in range(1 << n):
        for j in range(1 << n):
            terms = []
            for s in subsets(i & j):
                a, b = i ^ s, j ^ s
                k, l = a.bit_count(), b.bit_count()
                factor = phase(comb(k+l, 2))*shuffle(a, s)*shuffle(b, s)
                # d_A^*d_B with d_i=c_i^*. Reverse both strings before
                # calling the particle creation/annihilation routine.
                factor *= phase(comb(k, 2)+comb(l, 2))
                terms.append((a, b, factor))
            for t in range(1 << n):
                y, z = action(action((t, 1), i, False), j, True)
                got = {}
                for a, b, factor in terms:
                    k, u = action(action((t, factor), b, True), a, False)
                    got[k] = got.get(k, 0)+u
                require({k: v for k, v in got.items() if v} ==
                        ({y: z} if z else {}), "hole expansion")
                count += 1
    return count


def attenuation(seed, pairs):
    """Compare the local matrix with a full wedge expansion and partial trace."""
    n, dim = len(pairs), 1 << len(pairs)
    full = dim-1
    left = [prod((pairs[i][0] for i in members(x)), start=F(1))
            for x in range(dim)]
    right = [prod((pairs[i][1] for i in members(x)), start=F(1))
             for x in range(dim)]
    require(all(a*a+b*b == 1 and 2*a*a <= 1 for a, b in pairs),
            "orthogonal splitting into local and exterior modes")
    # Two real arrays for a complex amplitude. No parity or number
    # restriction is imposed on the new u state after a particle-hole change.
    psi = [(F((seed+3*x+2*x*x) % 11-5), F((3*seed+5*x+x*x) % 7-3))
           for x in range(dim)]
    norm = sum(x*x+y*y for x, y in psi)
    require(norm > 0, "nonzero input")
    h = [sum((pairs[i][0]**2 for i in members(full ^ x)), start=F(0))
         for x in range(dim)]
    tilted = [(x/right[full ^ t], y/right[full ^ t]) for t, (x, y) in enumerate(psi)]
    sroot = [left[x]*right[full ^ x] for x in range(dim)]
    require(sum(w*w for w in sroot) == 1, "reference law")
    wave = {}
    for x, (re, im) in enumerate(psi):
        for i in subsets(x):
            j = x ^ i
            w = shuffle(i, j)*left[i]*right[j]
            wave[i, j] = re*w, im*w
    require(sum(x*x+y*y for x, y in wave.values()) == norm, "exterior isometry")

    def prod_conj(x, y, sign=1):
        return (sign*(x[0]*y[0]+x[1]*y[1]),
                sign*(x[1]*y[0]-x[0]*y[1]))

    off = 0
    for i in range(dim):
        for j in range(dim):
            direct = [F(0), F(0)]
            output = [F(0), F(0)]
            for k in subsets(full ^ (i | j)):
                val = prod_conj(wave[i, k], wave[j, k])
                for p in range(2):
                    direct[p] += val[p]
            for t in range(dim):
                x, sign = action(action((t, 1), i, False), j, True)
                if not sign:
                    continue
                val = prod_conj(tilted[t], tilted[x], sign)
                for p in range(2):
                    output[p] += sroot[i]*sroot[j]*val[p]
            require(direct == output, "local matrix after the occupation tilt")
            off += int(i.bit_count() != j.bit_count() and direct[1] != 0)
    require(off > 0, "off-sector complex entries exercised")
    for x in range(dim):
        if h[x] > 1:
            continue
        for k in range(n+1):
            a = sum((left[t]**2/right[t]**2 for t in subsets(full ^ x)
                     if t.bit_count() == k), start=F(0))
            require(a*factorial(k) <= (2*h[x])**k, "hole Gram diagonal")
    return dim**2, off


def angular():
    r, E, k = symbols("r E k", positive=True)
    f = Function("u")(r)

    def lower(v):
        return diff(v, r)-k*v/r+v/k

    def upper(v):
        return -diff(v, r)-k*v/r+v/k

    for value, offset in ((upper(lower(f)), -1), (lower(upper(f)), 1)):
        check = value+diff(f, r, 2)-k*(k+offset)*f/r**2+2*f/r-f/k**2
        require(expand(check) == 0, "Coulomb angular factorization")
    u, v, b, a, ell = symbols("u v b a ell")
    expr = ((ell+1)*(((ell+1)/r-1/(ell+1))*u+b)
            +ell*((-ell/r+1/ell)*u-a))
    require(simplify(expr-(2*ell+1)*u/r-(ell+1)*b+ell*a) == 0,
            "successive angular flux")
    flux = diff(f, r)**2+2*(E+1/r)*f**2
    dflux = diff(flux, r).subs(diff(f, r, 2), -2*(E+1/r)*f)
    require(simplify(dflux+2*f*f/r**2) == 0, "radial flux derivative")
    s = Symbol("s", positive=True)
    y = Function("y")(s)
    z = sqrt(8*r)
    sol = r**Rational(1, 4)*y.subs(s, z)
    target = (2*r**Rational(-3, 4)*
              (diff(y, s, 2)+(1+E*s*s/8-3/(4*s*s))*y).subs(s, z))
    require(simplify(diff(sol, r, 2)+2*(E+1/r)*sol-target) == 0,
            "radial substitution")


def shells():
    for n in range(1, 25):
        p = [F((-1)**k*comb(n, k+1), factorial(k)) for k in range(n)]
        require(p[0] == n, "shell value at zero")
        norm = sum(a*b*factorial(i+j+2)
                   for i, a in enumerate(p) for j, b in enumerate(p))
        require(norm == 2*n*n, "radial shell normalization")
        p.append(F(0))
        for k in range(n):
            require((k+1)*(k+2)*p[k+1]+(n-1-k)*p[k] == 0,
                    "radial differential equation")


def condition():
    """Check projection and all small Schur minors, including off-diagonal."""
    v = Matrix([[1, x, x*x, x**3] for x in range(-2, 4)])
    P = v*(v.T*v).inv()*v.T
    require(P*P == P, "initial projection")
    count = 0
    for sites in [(0,), (1, 4), (2, 3)]:
        others = tuple(i for i in range(6) if i not in sites)
        m = P.extract(sites, sites)
        col = P.extract(range(6), sites)
        Q = P-col*m.inv()*col.T
        require(Q*Q == Q and Q*col == zeros(6, len(sites)),
                "conditioning removes the evaluation span")
        for k in range(5-len(sites)):
            for a in combinations(others, k):
                for b in combinations(others, k):
                    det = P.extract(sites+a, sites+b).det()
                    value = m.det()*Q.extract(a, b).det()
                    require(det == value, "conditional determinant")
                    count += 1
    return count


def scales():
    Z, R = symbols("Z R", positive=True)
    e, w = Z**Rational(-1, 3), Z**Rational(-2, 3)
    a = Z**Rational(-1, 6)*R**Rational(-5, 4)
    cost = Z**Rational(-1, 12)*R**Rational(5, 8)
    require(simplify(a*R**Rational(5, 2)-cost**2) == 0, "window term")
    require(simplify(e/a-cost**2) == 0, "energy term")
    for b in [F(0), F(2, 15)]:
        x = F(1, 6)+F(5, 4)*b
        require(x <= F(2, 3) and x >= b, "w <= a and aR <= 1")
        require(F(1, 12)-F(5, 8)*b >= 0, "range of the local limit")
    require(simplify(cost.subs(R, Z**Rational(2, 15))-1) == 0, "critical radius")
    require(simplify(Z**Rational(1, 3)*Z**Rational(1, 3)-Z/Z**Rational(1, 3)) == 0,
            "ball split")
    require(simplify(Z**2*Z**Rational(5, 3)/Z**2-Z**Rational(5, 3)) == 0,
            "energy of the rare configuration")
    for m in (1, 3, 17, 200):
        require(F(4*m, 1) <= 6*(1+F(2*m, 3)), "particle-count moment growth")
    for j in (1, 2, 3, 8, 100):
        d = 3*j
        require(F(1, 2)-F(d-1, 2*d) == F(1, 2*d), "gradient bootstrap")
        q = F(1, 2*(3*j+1))
        require(F(1, 2)-3*j*q == q, "smeared test balance")
        require(F(1, 12)*q/3 == F(1, 72*(3*j+1)), "gradient power")
    require(simplify(w**Rational(3, 2)*R**3/(w*R**Rational(5, 2))-sqrt(w*R))
            == 0, "screened projection")


def main():
    checks = normal_order(5)
    print(f"PASS  {checks} exterior basis actions for all hole orders")
    samples = [[(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)),
                (F(8, 17), F(15, 17)), (F(7, 25), F(24, 25))],
               [(F(0), F(1)), (F(20, 29), F(21, 29)),
                (F(3, 5), F(4, 5)), (F(20, 29), F(21, 29))]]
    entries = [attenuation(s, p) for s in (1, 2, 7) for p in samples]
    print(f"PASS  {sum(n for n, _ in entries)} partial-trace entries, "
          f"{sum(k for _, k in entries)} imaginary cross-sector terms")
    angular()
    shells()
    print("PASS  angular factors, radial flux, transformed ODE and 24 normalized shells")
    count = condition()
    scales()
    print(f"PASS  {count} conditional minors and the scale inequalities")


if __name__ == "__main__":
    main()
