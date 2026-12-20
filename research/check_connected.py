"""Exact finite-model checks for Connected-Pairs.tex.

Check the two Coulomb brackets on the full exterior basis, then compare
a first-order eigenvector calculation with subtraction of the one-body
response. No continuum or large-Z estimate follows from these tests.
"""
from fractions import Fraction as F
from itertools import combinations, product

from sympy import I, Rational, expand

from check_blocks import require
from check_nuclear import action, members


def mask(indices):
    return sum(1 << i for i in indices)


def brackets(n):
    def w(x, y):
        return F(1, 1+abs(x-y))

    def total(t):
        return sum(w(i, j) for i, j in combinations(members(t), 2))

    def field(state, i, create=False, commutator=False):
        t, sign = state
        out, coeff = action((t, sign), 1 << i, create)
        if commutator:
            coeff *= total(out)-total(t)
        return out, coeff

    def matrix_element(*terms):
        entries = {}
        for index, coefficient in terms:
            entries[index] = entries.get(index, 0)+coefficient
        return {s: c for s, c in entries.items() if c}

    count = 0
    for t, i, j in product(range(1 << n), range(n), range(n)):
        v = t, 1
        A = field(v, i, commutator=True)
        for create in (False, True):
            B = field(v, j, create)
            lhs = matrix_element(field(A, j, create),
                                 field(B, i, commutator=True))
            if create:
                # -δij dΓ(w_i) + wij a*_j a_i
                direct = -int(i == j)*sum(w(i, k) for k in members(t))
                k, value = field(field(v, i), j, True)
                rhs = matrix_element((t, direct), (k, w(i, j)*value))
            else:
                k, value = field(field(v, i), j)
                rhs = matrix_element((k, -w(i, j)*value))
            require(lhs == rhs, "pair and particle-hole brackets")
            count += 1
    return count


def response(energies):
    labels = range(len(energies))
    occ = [i for i in labels if energies[i] < 0]
    virtual = set(labels)-set(occ)
    full = mask(occ)
    pairs = list(combinations(labels, 2))
    basis = [mask(s) for s in combinations(labels, len(occ))]

    def interaction(p, q):
        # A complex Hermitian operator on antisymmetric pairs.
        i, j = pairs.index(p)+1, pairs.index(q)+1
        return 1+i*j+I*(i-j)

    def excitation(t, out, inp):
        return action(action((t, 1), mask(inp), False), mask(out), True)

    source = dict.fromkeys(basis, 0)
    for p, q in product(pairs, repeat=2):
        t, sign = excitation(full, p, q)
        if sign:
            source[t] += sign*interaction(p, q)
    e0 = sum(energies[i] for i in occ)
    first = {full: 0}
    for t in basis:
        if t != full:
            gap = sum(energies[i] for i in members(t))-e0
            require(gap > 0, "gapped reference")
            first[t] = expand(-source[t]*Rational(1, gap))

    def derivative(row, column):
        t, sign = excitation(full, column, row)
        s, sign2 = excitation(full, row, column)
        return sign*first.get(t, 0).conjugate()+sign2*first.get(s, 0)

    def base(i, j):
        return int(i == j and i in occ)

    def g(i, j):
        return derivative((i,), (j,))

    def transfer(p, q):
        if not set(p) <= virtual or not set(q) <= set(occ):
            return 0
        gap = sum(energies[i] for i in p)-sum(energies[i] for i in q)
        return expand(interaction(p, q)*Rational(1, gap))


    disconnected = nonzero = 0
    for p, q in product(pairs, repeat=2):
        i, j = p
        k, l = q
        linear = (g(i, k)*base(j, l)+base(i, k)*g(j, l)
                  -g(i, l)*base(j, k)-base(i, l)*g(j, k))
        connected = expand(derivative(p, q)-linear)
        target = -transfer(p, q)-transfer(q, p).conjugate()
        require(connected == target, "projected transfer after one-body subtraction")
        disconnected += int(linear != 0)
        nonzero += int(connected != 0)
    require(disconnected > 0 and nonzero > 0, "both responses present")
    return len(pairs)**2, disconnected, nonzero


def powers():
    w = F(2, 3)
    require(2*w > 1, "two contractions")
    require(w/2+w == 1, "three-field little-oh is required")
    require(F(1, 2)-w < 0, "integrated bracket with two spectators")
    require(F(5, 6) > w, "centered field gain")
    for k in (1, 2, 3):
        for j in range(0, 6):
            s = F(j, 10)
            require(-w+s-k*s/2 == -w-s*(F(k, 2)-1),
                    "largest dyadic energy")


def main():
    count = brackets(5)
    cases = [response(e) for e in ((-8, -4, -3, 2, 4, 9),
                                  (1, -2, 1, -2, 3, -2),
                                  (-5, 1, 4, 3, 2, -1))]
    print(f"PASS  {count} interaction brackets and "
          f"{sum(x for x, _, _ in cases)} pair-response entries")
    print(f"PASS  {sum(y for _, y, _ in cases)} disconnected terms and "
          f"{sum(z for _, _, z in cases)} nonzero pair transitions")
    powers()
    print("PASS  sign, sector and integrated exponent checks")


if __name__ == "__main__":
    main()
