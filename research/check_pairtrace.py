"""Exact finite-spin checks for Pair-Trace.tex.

Compute the opposite-spin covariance derivative by perturbing site-space
amplitudes. Compare with the independent transition-density Gram formula
and check strict negativity on proper subsets. These tests do not imply
the continuum estimates or the measure-theoretic strictness argument.
"""
from fractions import Fraction as F
from itertools import combinations, product

from check_blocks import require


def det(a):
    if not a:
        return F(1)
    return sum((-1)**k * a[0][k] *
               det([row[:k] + row[k + 1:] for row in a[1:]])
               for k in range(len(a)))


def trial(v, energies):
    site = range(4)
    pairs = tuple(combinations(site, 2))
    states = tuple(product(pairs, repeat=2))
    norm = sum(x*x for x in v)
    q = [[int(i == j) - F(2*v[i]*v[j], norm) for j in site] for i in site]
    for i, j in product(site, repeat=2):
        require(sum(q[i][k]*q[j][k] for k in site) == int(i == j),
                "orthogonal spinless modes")
    p = [[sum(q[i][k]*q[j][k] for k in (0, 1)) for j in site] for i in site]
    w = [[F(1, 1 + abs(i - j)) for j in site] for i in site]
    for n in range(1, 5):
        require(det([row[:n] for row in w[:n]]) > 0, "positive interaction")
    ground = ((0, 1), (0, 1))

    def wedge(s, orbital):
        i, j = s
        a, b = orbital
        return q[i][a]*q[j][b] - q[i][b]*q[j][a]

    def vector(orbital):
        up, down = orbital
        return [wedge(x, up)*wedge(y, down) for x, y in states]

    def energy(orbital):
        return sum(energies[i] for spin in orbital for i in spin)

    def potential(occupation):
        up, down = occupation
        return sum(w[i][j] for i, j in combinations(up + down, 2))

    psi = vector(ground)
    source = [potential(s)*a for s, a in zip(states, psi)]
    require(sum(a*a for a in psi) == 1, "reference normalization")
    first = [F(0)] * len(states)
    for orbital in states:
        if orbital == ground:
            continue
        mode = vector(orbital)
        gap = energy(orbital) - energy(ground)
        require(gap > 0, "nondegenerate leading state")
        weight = -sum(a*b for a, b in zip(mode, source))/gap
        first = [a + weight*b for a, b in zip(first, mode)]
    derivative = [2*a*b for a, b in zip(first, psi)]
    require(sum(derivative) == 0, "first variation of total probability")
    direct = [[sum(c*(int(i in x)-p[i][i])*(int(j in y)-p[j][j])
                   for c, (x, y) in zip(derivative, states))
               for j in site] for i in site]

    gaps = [(a, b) for a in (0, 1) for b in (2, 3)]
    gap = [energies[b]-energies[a] for a, b in gaps]
    transition = [[q[i][a]*q[i][b] for i in site] for a, b in gaps]
    for i, j in product(site, repeat=2):
        at_zero = sum(f[i]*f[j] for f in transition)
        require(at_zero == int(i == j)*p[i][i] - p[i][j]**2,
                "generator of the projection at time zero")

    modes = range(len(gaps))
    gram = [[sum(transition[a][i]*w[i][j]*transition[b][j]
                 for i, j in product(site, repeat=2))/(gap[a] + gap[b])
             for b in modes] for a in modes]
    response = [[-2*sum(transition[a][i]*gram[a][b]*transition[b][j]
                        for a, b in product(modes, repeat=2))
                 for j in site] for i in site]
    require(response == direct, "ordered opposite-spin derivative")
    require(all(sum(row) == 0 for row in response),
            "whole finite system has the constant null direction")
    count = 0
    for n in range(1, 4):
        for sub in combinations(site, n):
            require(det([[-response[i][j] for j in sub] for i in sub]) > 0,
                    "strict sign on proper subsets")
            count += 1
    return len(states), count


def scales():
    for n in range(1, 18):
        h = F(1, 2**n)
        z = h**-18
        w = h**12
        cutoff = h**-3
        require(w**3 * z**2 == 1, "Thomas-Fermi field scale")
        require(cutoff**-1 + cutoff*h**6 + cutoff**2*w == 2*h**3+h**6,
                "point kernel integration")
        require(h**4+h**2*h+h**4/h <= 3*h**3, "trace norm integration")
        require(z*h**6*h**15 == h**3, "one against three fields")
        require(z*w*w == h**6, "discarded spin-coherence square")
        require(h**18/h**3 == h**15, "low triple endpoint")
        require(h**6*h**-6 == 1, "conditional field count")


if __name__ == "__main__":
    scales()
    cases = [((1, 2, 3, 4), (-5, -2, 3, 7)),
             ((4, -1, 2, 3), (-4, -1, 2, 6)),
             ((1, 3, -2, 1), (-2, -2, 1, 1))]
    for vector, spectrum in cases:
        size, tests = trial(vector, spectrum)
        print(f"PairTrace {spectrum}: {size} states, 16 entries and "
              f"{tests} proper principal minors passed")
