"""Finite checks for Contact-Weyl.tex. Requires SymPy.

The ordered-coordinate model tests both the spin convention and the
multiplicity of the terms with two different remaining labels. All
wavefunction and kernel entries are exact complex rational numbers.
"""
from itertools import combinations, product
from math import factorial, isqrt, pi
from random import Random

import sympy as sp


def require(ok, label):
    if not ok:
        raise ValueError(label)


def gram(x):
    return (x.H*x).applyfunc(sp.expand)


def frozen_case(sites, electrons, fraction, rng):
    orbitals = 2*sites
    labels = range(orbitals)
    rng_values = {s: rng.randint(-4, 4)+sp.I*rng.randint(-3, 3)
                  for s in combinations(labels, electrons)}
    norm2 = sum(sp.expand(c*sp.conjugate(c)) for c in rng_values.values())

    def wave(sequence):
        sorted_seq = tuple(sorted(sequence))
        if sorted_seq not in rng_values:
            return sp.S.Zero
        sign = (-1)**sum(sequence[i] > sequence[j]
                         for i, j in combinations(range(electrons), 2))
        return sign*rng_values[sorted_seq]

    # The first coordinate is smoothed on the spatial sites only. The
    # remaining coordinates are never transformed by this multiplier.
    smooth = (1-fraction)*sp.eye(sites)+fraction*sp.ones(sites)/sites

    def smoothed(first, others):
        pos, spin = divmod(first, 2)
        return sp.expand(sum(smooth[pos, z]*wave((2*z+spin,)+others)
                             for z in range(sites)))

    # A real symmetric spatial kernel, zero on the diagonal as for |x-y|/2.
    kernel = sp.Matrix(sites, sites, lambda i, j: abs(i-j)/2)
    kspin = sp.kronecker_product(kernel, sp.eye(2))
    tuples = tuple(product(labels, repeat=electrons-1))
    raw = sp.zeros(len(tuples), orbitals)
    for row, others in enumerate(tuples):
        for x in range(sites):
            for spin in (0, 1):
                raw[row, 2*x+spin] = sum(kernel[y//2, x]*smoothed(2*(y//2)+spin, others)
                                            for y in others)
    full = gram(raw)/(factorial(electrons-1)*norm2)
    equal = sp.zeros(orbitals)
    for y in range(sites):
        rows = tuple(product(labels, repeat=electrons-2))
        pairs = sp.Matrix([[smoothed(2*y+s, (2*y+t,)+rest) for s in (0, 1)]
                           for t in (0, 1) for rest in rows])
        local = gram(pairs)/(factorial(electrons-2)*norm2)
        equal[2*y:2*y+2, 2*y:2*y+2] = local
        if fraction == 0:
            # Direct opposite-spin order, without the spin reversal.
            contact = sum(sp.expand(abs(wave((2*y, 2*y+1)+rest))**2) for rest in rows)
            contact /= factorial(electrons-2)*norm2
            require(local == contact*sp.eye(2), "contact spin convention")
    cross = sp.zeros(orbitals)
    if electrons >= 3:
        for y, z in product(range(sites), repeat=2):
            others = [(2*y+t, 2*z+v)+rest for t, v in product((0, 1), repeat=2)
                      for rest in product(labels, repeat=electrons-3)]
            a = sp.Matrix([[smoothed(2*y+s, tail) for s in (0, 1)] for tail in others])
            b = sp.Matrix([[smoothed(2*z+s, tail) for s in (0, 1)] for tail in others])
            block = (a.H*b).applyfunc(sp.expand)/(factorial(electrons-3)*norm2)
            cross[2*y:2*y+2, 2*z:2*z+2] = block
        require(cross != sp.zeros(orbitals), "nonzero distinct-label term")
    expected = kspin.H*(equal+cross)*kspin
    require((full-expected).applyfunc(sp.expand) == sp.zeros(orbitals), "frozen Gram identity")
    # The total spectral mass agrees in the positive product even with
    # negative directions in individual off-diagonal blocks.
    require(full.trace() > 0, "nontrivial norm")


def frozen():
    rng = Random(913250)
    models = [(3, 2), (3, 3), (3, 4), (4, 3)]
    for (sites, particles), t in product(models, [sp.S.Zero, sp.Rational(1, 4)]):
        frozen_case(sites, particles, t, rng)
    print("frozen Gram: 8 exact ordered-coordinate systems, 2 to 4 particles")


def contact_flux():
    r = sp.Symbol("r", positive=True)
    laplacian = lambda x: sp.diff(r*r*sp.diff(x, r), r)/r**2
    k = r/2
    require(sp.simplify(laplacian(k)-1/r) == 0, "three-dimensional pole")
    require(sp.simplify(4*sp.pi*r**2*sp.diff(laplacian(k), r)+4*sp.pi) == 0,
            "biharmonic flux")
    require(sp.simplify(-(laplacian(k)+laplacian(k))/2+1/r) == 0, "two-body kinetic sum")
    print("cusp: exact pole and biharmonic flux -4*pi")


def lattice_count(radius):
    # The mode at zero is assigned multiplier zero, so omit it.
    r2 = radius*radius
    half = 0
    for i in range(radius+1):
        for j in range(isqrt(r2-i*i)+1):
            half += (1 if i == 0 else 2)*(1 if j == 0 else 2)*(2*isqrt(r2-i*i-j*j)+1)
    return half-1


def lattice():
    for m in (8, 32, 128, 512):
        count = lattice_count(m)
        threshold = 4*pi/(2*pi*m)**4
        observed = count*threshold**.75
        predicted = (4*pi)**.75/(6*pi*pi)
        ratio = observed/predicted
        require(abs(ratio-1) <= 4/m, "lattice volume bracket")
        if m == 512:
            require(abs(ratio-1) < 1e-4, "fine lattice coefficient")
        print(f"scalar unit cube: m={m}, lattice count={count}, ratio={ratio:.9f}")


if __name__ == "__main__":
    contact_flux()
    lattice()
    frozen()
