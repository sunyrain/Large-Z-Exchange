"""Exact checks for Occupation-Tails.tex. No continuum or atomic assumptions tested."""
from fractions import Fraction as Q
from itertools import combinations, product

from sympy import Rational, diag, eye, zeros

from check_blocks import compressions, lift, states


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def quarter_tests():
    """Use the earlier exterior-space data with the smaller middle coefficient."""
    occ = [Rational(v, 42) for v in [25, 25, 16, 16, 1, 1]]
    eta = diag(*occ)
    count = 0
    for F in compressions():
        N = lift(F)
        free = (F * F * eta - F * eta * F * eta).trace()
        n = (F * eta).trace()
        deficits = [free - (s * N * N).trace() + n*n for s in states()]
        for h in range(7):
            for end in range(h, 7):
                G = diag(*[int(h <= i < end) for i in range(6)])
                B = G * F * G
                E = G * eta - G/2
                mid = (B * B).trace()/4
                correction = (B * E * B * E).trace()
                require(correction >= 0 and mid - correction ==
                        (B * eta * B * (eye(6) - eta)).trace(), "quarter identity")
                m = sum(F[i, i] for i in range(end))
                b = (sum(F[i, i]*(1-occ[i]) for i in range(h))
                     + sum(F[i, i]*occ[i] for i in range(end, 6)))
                for D in deficits:
                    require(max(0, D-mid-2*b)**2 <= 8*m*m*b, "quarter local bound")
                    require(max(0, D-mid)**2 <= 18*(m+b)**2*min(1, b), "integrable bound")
                    count += 1
    # A diagonal projection and a half-filled pair give equality in the identity.
    B = diag(1, 0)
    require((B * (eye(2)/2) * B * (eye(2)/2)).trace() == Rational(1, 4), "half")
    return count


def transition(mask, dst, src):
    """Matrix element of a^*(dst) a(src), with anticommutation signs."""
    if not mask & (1 << src):
        return None, 0
    swaps = (mask & ((1 << src) - 1)).bit_count()
    mask ^= 1 << src
    if mask & (1 << dst):
        return None, 0
    swaps += (mask & ((1 << dst) - 1)).bit_count()
    return mask | (1 << dst), (-1)**swaps


def flip(mask, i):
    src = 2*i + ((mask >> (2*i+1)) & 1)
    return transition(mask, src ^ 1, src)


def cell_tests(z, scale):
    """Integer amplitudes scale and -1 avoid normalizing square roots."""
    pairs = list(combinations(range(z), 2))
    B = len(pairs)
    norm = scale**2+B
    eta = Q(B, norm)
    require(0 < eta <= Q(1, 100), "eta")
    base = sum(1 << (2*i) for i in range(z))
    psi = {base: scale}
    for i, j in pairs:
        psi[base ^ (3 << (2*i)) ^ (3 << (2*j))] = -1
    require(sum(a*a for a in psi.values()) == norm, "norm")
    q = 2*eta/z
    matrix = zeros(2*z)
    for mask, c in psi.items():
        for dst in range(2*z):
            for src in range(2*z):
                target, sign = transition(mask, dst, src)
                if sign:
                    matrix[dst, src] += c*sign*psi.get(target, 0)
    require(matrix == diag(*([norm*(1-q), norm*q]*z)), "one-body matrix")
    require(2*z*q == 4*eta, "tail normalization")
    for i, j in pairs:
        total = 0
        for mask, c in psi.items():
            middle, s1 = flip(mask, j)
            target, s2 = flip(middle, i)
            total += c*s1*s2*psi.get(target, 0)
        require(total == -2*scale + 2*(z-2), "coherent and swap terms")
        require(total < 0 and Q(total*z, norm)**2 >= eta, "uniform gain")
    return B


def selection_tests():
    """Enumerate matched mixtures and spin-averaged one-particle cells."""
    tested = 0
    for z in range(2, 15, 2):
        signs = [tuple(x for v in bits for x in (v, -v))
                 for bits in product((-1, 1), repeat=z//2)]
        require(all(sum(s[i] for s in signs) == 0 for i in range(z)), "marginals")
        for i, j in combinations(range(z), 2):
            matched = i//2 == j//2
            # Four symbolic cell pair costs. Coefficients are frequencies.
            coeff = [Q(sum((s[i], s[j]) == t for s in signs), len(signs))
                     for t in product((-1, 1), repeat=2)]
            expected = [Q(0), Q(1, 2), Q(1, 2), Q(0)] if matched else [Q(1, 4)]*4
            require(coeff == expected, "paired cost and independence")
            tested += 1
        # Each spatial cell carries two independent spin choices across cells.
        spins = list(product((0, 1), repeat=z))
        require(all(sum(s[i] for s in spins)*2 == len(spins) for i in range(z)),
                "spin ensemble")
        self_energy = sum(Q(3+i, 5+i) for i in range(z))
        cross = sum(Q(1, 2+j-i) for i, j in combinations(range(z), 2))
        I = 2*self_energy
        U, X, W = cross+self_energy/2, self_energy/4, cross
        require(U-X-W == I/8, "saturation")
    return tested


def main():
    checks = quarter_tests()
    cases = [2, 3, 4, 5, 8, 13, 20]
    pairs = sum(cell_tests(z, scale) for z in cases for scale in (8*z, 103*z))
    selection = selection_tests()
    require(checks == 756 and pairs == 632 and selection == 252, "case count")
    print(f"PASS  {checks} rational block cases with the quarter coefficient")
    print(f"PASS  {pairs} signed double flips over {2*len(cases)} normalized wedge states")
    print(f"PASS  {selection} matched or independent cell pairs and 7 spin mixtures")
    print("The analytic bounds and the atomic tail hypothesis require separate review.")


if __name__ == "__main__":
    main()
