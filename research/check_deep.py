"""Exact tests for Deep-Holes.tex.

Use a finite orbital rotation to test the full shifted addition field and
both source sectors. Additional tests cover excitation ordering, leading
finite-mode probabilities and distributional Fourier coefficients.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from sympy import I, Matrix, Rational, expand

from check_blocks import require
from check_nuclear import action, members


def mask(indices):
    return sum(1 << i for i in indices)


def norm(state):
    return expand(sum(v.conjugate()*v for v in state.values()))


def apply(state, f, create):
    result = {}
    for old, v in state.items():
        for i, coeff in enumerate(f):
            new, sign = action((old, 1), 1 << i, create)
            if sign:
                w = coeff if create else coeff.conjugate()
                result[new] = result.get(new, 0)+sign*w*v
    return {s: expand(v) for s, v in result.items() if expand(v)}


def test_source():
    # Complex rational unitary with both occupied and empty orbitals.
    n = 6
    occ = range(3)
    vir = range(3, n)
    labels = range(n)
    z = Matrix([1+I, 2, 1-2*I, -1, I, 2+I])
    u = (Matrix.eye(n)-(1+I)*z*z.H/expand((z.H*z)[0])).applyfunc(expand)
    require((u.H*u).applyfunc(expand) == Matrix.eye(n), "unitary rotation")
    P = (u[:, :3]*u[:, :3].H).applyfunc(expand)
    det = {mask(s): expand(u.extract(s, occ).det()) for s in combinations(labels, 3)}
    require(norm(det) == 1, "reference determinant")
    w = Matrix(n, n, lambda x, y: Rational(1, 1+abs(x-y)))
    h = [Rational(1, 2+x) for x in labels]

    def interaction(s):
        return sum(w[i, j] for i, j in combinations(members(s), 2))

    def shift(s):
        return sum(h[x] for x in members(s))

    def coeff(state, vec):
        return expand(sum(v.conjugate()*state.get(s, 0) for s, v in vec.items()))

    count = 0
    pairs = {}
    for j in labels:
        f = u[:, j]
        wdet = {s: interaction(s)*v for s, v in det.items()}
        extra = apply(det, f, True)
        old = apply(wdet, f, True)
        shifted = {s: expand((interaction(s)-shift(s))*extra.get(s, 0)-old.get(s, 0))
                   for s in set(extra) | set(old)}
        source = {}
        for s, v in det.items():
            for x in labels:
                new, sign = action((s, 1), 1 << x, True)
                if sign:
                    d = sum(w[x, y]-h[y] for y in members(s))-h[x]
                    source[new] = source.get(new, 0)+v*sign*f[x]*d
        source = {s: expand(v) for s, v in source.items()}
        require(all(source.get(s, 0) == shifted.get(s, 0)
                    for s in set(source) | set(shifted)), "shifted addition")
        values = []
        for a in vir:
            direct = sum(u[x, a].conjugate()*f[x]*(w[x, y]-h[y])*P[y, y]
                         for x, y in product(labels, repeat=2))
            exchange = sum(u[x, a].conjugate()*P[x, y]*w[x, y]*f[y]
                           for x, y in product(labels, repeat=2))
            if j not in occ:
                exchange += sum(u[x, a].conjugate()*f[x]*h[x] for x in labels)
            value = coeff(source, apply(det, u[:, a], True))
            require(value == expand(direct-exchange), "one-particle source")
            values.append(value)
            count += 1
        for a, b in combinations(vir, 2):
            for i in occ:
                v = apply(apply(apply(det, u[:, i], False), u[:, b], True),
                          u[:, a], True)
                value = coeff(source, v)
                matrix_element = sum(
                    u[x, a].conjugate()*u[y, b].conjugate()
                    *(f[x]*u[y, i]*(w[x, y]-h[y])-f[y]*u[x, i]*(w[y, x]-h[x]))
                    for x, y in product(labels, repeat=2))
                require(value == expand(matrix_element), "pair-hole source")
                if j in occ:
                    pairs[j, i, a, b] = value
                values.append(value)
                count += 1
        require(norm(source) == norm(dict(enumerate(values))), "no higher sectors")
    require(any(pairs.values()), "nonzero joint source")
    for (i, j, a, b), val in pairs.items():
        require(val == -pairs[j, i, a, b], "two-hole sign")
    return count


def hole_signs():
    cases = 0
    for n in range(2, 7):
        full = (1 << n)-1
        for holes in range(1 << n):
            # d_i^*=a_i. Building an ascending hole wedge acts on the
            # determinant in reverse order. Undo in the opposite order.
            s = (full, 1)
            for i in reversed(members(holes)):
                s = action(s, 1 << i, False)
            for detect in range(1 << n):
                t = s
                for i in members(detect):
                    t = action(t, 1 << i, True)
                require((t[1] if t[0] == full else 0) == int(holes == detect),
                        "exact sector selector")
                cases += 1
    return cases


def jets():
    total = 0
    for ell, j, n in product(range(11), range(12), range(1, 19)):
        terms = []
        for q in range(min(n-1, j)+1):
            # Common positive factors and phase from the solid harmonic
            # are suppressed. Keep the signed transverse Laplacians.
            k = j-q
            first = prod(-2*u*(2*u+2*ell+1) for u in range(k+1, j+1))
            second = prod(-(-2-2*ell-2*i)*(-1-2*i) for i in range(k))
            terms.append(first*second)
            require(2*(n-1-q)-2-2*ell-2*k == 2*(n-1)-2-2*ell-2*j,
                    "common Fourier power")
        require(abs(sum(terms)) == sum(abs(x) for x in terms) > 0,
                "no cancellation, including diagonal distributions")
        total += 1
    return total


def quasi_free():
    # A diagonal model with a genuine two-hole term at first order.
    for n in range(2, 7):
        modes = range(n)
        weights = {1 << i: F(i+1, 2*n*n) for i in modes}
        weights.update({(1 << i) | (1 << j): F(i+j, 2*n**3)
                        for i, j in combinations(modes, 2)})
        a = sum(v for s, v in weights.items() if s.bit_count() == 1)
        b = sum(v for s, v in weights.items() if s.bit_count() == 2)
        for Z in (7, 13, 101):
            step = F(1, Z*Z)
            law = {s: step*v for s, v in weights.items()}
            law[0] = 1-(a+b)*step
            require(sum(law.values()) == 1 and min(law.values()) >= 0,
                    "finite true distribution")
            require(sum(s.bit_count()*v for s, v in law.items()) == (a+2*b)*step,
                    "matching mean occupation")
            q = [weights[1 << i]*step for i in modes]
            free = {s: prod(p if s >> i & 1 else 1-p for i, p in enumerate(q))
                    for s in range(1 << n)}
            test = sum(free[s] for s in free if s.bit_count() >= 2)
            distance = sum(abs(free[s]-law.get(s, 0)) for s in free)
            require(2*(step*b-test) <= distance <= 2*step*b+4*step**2,
                    "trace distance and two-hole witness")
            require(test <= (step*a)**2, "independent pair probability")


def main():
    source = test_source()
    cases = hole_signs()
    print(f"PASS  {source} source amplitudes and {cases} exact hole selectors")
    powers = jets()
    quasi_free()
    print(f"PASS  {powers} homogeneous Fourier tests and 15 product-law comparisons")


if __name__ == "__main__":
    main()
