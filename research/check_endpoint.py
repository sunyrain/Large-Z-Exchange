"""Exact tests for Nuclear-Endpoint.tex.

Verify the Wick basis in the sandwiched norm, signs and multiplicities in
the exterior expansion, omission of one energy index and radial transfer.
These tests do not bound the spectral remainder or prove the limit.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod

from sympy import I, Matrix, Rational, expand, simplify, sqrt, symbols

from check_blocks import require
from check_nuclear import action, members


def dual_basis():
    data = [(F(3, 5), F(4, 5)), (F(12, 13), F(5, 13)),
            (F(8, 17), F(15, 17)), (F(24, 25), F(7, 25))]
    n = len(data)
    require(all(a*a+b*b == 1 and min(a, b) > 0 for a, b in data),
            "Pythagorean occupation amplitudes")
    roots = [prod(a if s >> i & 1 else b for i, (a, b) in enumerate(data))
             for s in range(1 << n)]
    require(sum(a*a for a in roots) == 1, "reference trace")
    by_entry = {}
    for m in range(1 << (2*n)):
        for s in range(1 << n):
            t, x = s, F(1)
            for i in reversed(range(n)):
                pair = (m >> (2*i)) & 3
                if pair == 3:
                    x *= ((t >> i) & 1)-data[i][0]**2
                elif pair:
                    t, sign = action((t, 1), 1 << i, pair == 1)
                    x *= sign
            if x:
                by_entry.setdefault((s, t), []).append((m, x))
    gram = {}
    for (s, t), entries in by_entry.items():
        for m, x in entries:
            for r, y in entries:
                gram[m, r] = gram.get((m, r), 0)+roots[s]*roots[t]*x*y
    expected = {(m, m): prod(prod(data[i//2]) for i in members(m))
                for m in range(1 << (2*n))}
    require({k: x for k, x in gram.items() if x} == expected,
            "full sandwiched Gram matrix")
    return (1 << (2*n))**2


def basis_action(psi, i, create):
    out = {}
    for a, x in psi.items():
        b, sign = action((a, 1), 1 << i, create)
        if sign:
            out[b] = sign*x
    return out


def inner(left, right):
    return expand(sum(x.conjugate()*right.get(i, 0) for i, x in left.items()))


def normal_expansion():
    # A global superposition of even sectors with complex amplitudes.
    n = 6
    psi = {i: (i % 11-5)+I*(i % 7-3)
           for i in range(1 << n) if i.bit_count() % 2 == 0}
    # Each row consists of creator coefficients followed by annihilators.
    # Use two orthogonal, nondiagonal bases for particles and holes.
    H = Matrix([[1, -2, -2], [-2, 1, -2], [-2, -2, 1]])/3
    data = [(3, 4, 5), (12, 5, 13), (8, 15, 17)]
    coefficients = []
    occupations = []
    for i, (p, q, r) in enumerate(data):
        xp = [H[i, j]*Rational(q, r)*I**j for j in range(3)]
        xh = [H[i, 2-j]*Rational(p, r)*I**(j+1) for j in range(3)]
        coefficients.append([v.conjugate() for v in xp]+[0]*6+
                            [v.conjugate() for v in xh])
        coefficients.append([0]*3+xh+xp+[0]*3)
        occupations.append(Rational(p*p, r*r))
    matrix = Matrix(coefficients)

    def letter(row, state):
        out = {}
        for j, coeff in enumerate(coefficients[row]):
            if coeff:
                for t, y in basis_action(state, j % n, j < n).items():
                    out[t] = out.get(t, 0)+coeff*y
        return {t: expand(y) for t, y in out.items() if y}

    def subset_column(s):
        state = psi
        for i in members(s):
            state = basis_action(state, i, False)
        return state

    columns = [subset_column(s) for s in range(1 << n)]
    rows = 0
    for subset in range(1 << n):
        indices = members(subset)
        state = psi
        for i in reversed(range(n//2)):
            joint = (subset >> (2*i)) & 3
            old = state
            if joint & 2:
                state = letter(2*i+1, state)
            if joint & 1:
                state = letter(2*i, state)
            if joint == 3:
                for s, x in old.items():
                    state[s] = expand(state.get(s, 0)-occupations[i]*x)
        direct = inner(psi, state)
        # Every column with a particle creator in an even row or hole
        # creator in an odd row that cannot match the chosen letters
        # gives a zero determinant. Skip these zero blocks before expansion.
        even = sum(i % 2 == 0 for i in indices)
        odd = len(indices)-even
        expanded = 0
        for left in combinations((0, 1, 2, 9, 10, 11), even):
            for right in combinations((3, 4, 5, 6, 7, 8), odd):
                p = sorted(i for i in left+right if i < n)
                q = sorted((i-n for i in left+right if i >= n), reverse=True)
                sub = matrix.extract(indices, p+[n+i for i in q])
                det = sub.det(method="domain-ge")
                xp = sum(1 << i for i in p)
                xq = sum(1 << i for i in q)
                expanded += det*inner(columns[xp], columns[xq])
                rows += 1
        require(expand(direct-expanded) == 0, "Wick shuffle and exterior map")
        if len(indices) % 2:
            require(direct == 0, "odd coefficients vanish")
    # Test omission even when a mode is repeated between the two strings.
    tests = 0
    for left in columns[:16]:
        for right in columns[:16]:
            lhs = 0
            for i in range(n):
                z = inner(basis_action(left, i, False), right)
                lhs += expand(z*z.conjugate())
            require(lhs <= inner(left, left)*inner(right, right),
                    "single-index CAR estimate")
            tests += 1
    return rows, tests


def summation():
    weights = [F(1, 2**n) for n in (0, 2, 2, 5, 6, 7, 8)]
    for s in range(1 << len(weights)):
        occupied = members(s)
        energy = sum(weights[i] for i in occupied)
        for k in range(len(occupied)+1):
            monomials = sum(prod(weights[i] for i in xs)
                            for xs in combinations(occupied, k))
            require(factorial(k)*monomials <= energy**k, "factorial moment")
    for k in range(2, 17):
        for p in range(k+1):
            q = k-p
            if p:
                require(factorial(k) <= k*2**(k-1)*factorial(p-1)*factorial(q),
                        "factorial after omission")
            for n in range(21):
                # A list in each of the two strings, each entry in 0..n.
                total = comb(n+p, p)*comb(n+q, q)
                below = comb(n-1+p, p)*comb(n-1+q, q) if n else 0
                require(total-below <= 2**k*comb(n+k-1, k-1),
                        "weakly ordered bands and largest index")
        # sqrt(1/2) < 3/4, whose negative-binomial sum is 4^k.
        require(sum(comb(n+k-1, k-1)*F(3, 4)**n for n in range(50)) <= 4**k,
                "geometric summation with repeated bands")


def radial():
    r, j = symbols("r j", positive=True)
    A = Matrix([[1-j**2/r, j/sqrt(r)],
                [j*sqrt(r)*(-2/r+j**2/r**2), 1-j**2/r]])
    metric = Matrix.diag(2-j**2/r, 1)
    previous = Matrix.diag(2-(j-1)**2/r, 1)
    loss = Matrix.diag((2*j-1)/r, 0)
    require((A.T*metric*A-previous+loss).applyfunc(simplify) == Matrix.zeros(2),
            "zero-energy transfer contraction")
    for side in (1, -1):
        for n in range(1, 13):
            # Endpoints of the central quarters alternate.
            nodes = [side*(1+F(8*i+(3 if i % 2 else 5), 8*n))
                     for i in range(n)]
            x = F(-side*2, 3)
            lagrange = [prod((x-b)/(a-b) for b in nodes if a != b)
                        for a in nodes]
            for i, weight in enumerate(lagrange):
                require(abs(weight)*factorial(i)*factorial(n-1-i)
                        <= (4*n)**(n-1), "one-sided interpolation weight")
            for k in range(n):
                require(sum(w*a**k for a, w in zip(nodes, lagrange)) == x**k,
                        "exact polynomial reconstruction")


def noise():
    # R=Z^r. Every exponent is affine. The five contributions are bounded
    # by beta=Z^{-1/3} R^{3/2} and also tend to zero at critical scaling.
    for r in (F(0), F(2, 9)):
        w = -F(2, 3)
        beta = w/2+3*r/2
        terms = [w+5*r/2, 2*w+4*r,
                 (w+21*r/8)*F(4, 3), (3*r/2+5*w/8)*F(4, 3)]
        require(max(terms) <= beta and max(terms) < 0, "all noise traces")
        require(w <= -3*r and w+3*r/2 <= 0, "actual cutoff and radius")
        require(3*r/2+w/4+3*w/8 == 3*r/2+5*w/8, "Schatten high tail")
        require((w+3*r/2)/2 == w/2+3*r/4, "inverse fourth power")
        require(beta <= 0 and (beta == 0) == (r == F(2, 9)), "critical power")


def main():
    gram = dual_basis()
    rows, tests = normal_expansion()
    print(f"PASS  {gram} dual Gram entries, {rows} exterior minors "
          f"and {tests} single-index bounds")
    summation()
    radial()
    noise()
    print("PASS  factorial and dyadic counts, radial transfer, "
          "interpolation and noise scales")


if __name__ == "__main__":
    main()
