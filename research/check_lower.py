"""Exact finite checks for the double-excitation trial in Correlation-Lower.

Use an interacting Hamiltonian diagonal in a site basis and a complex
rotation of the orbitals. Compare its full three-particle exterior matrix
with the normal-ordered two-particle/two-hole block entry by entry.
Continuum estimates and the logarithmic bound need separate review.
"""
from fractions import Fraction as F
from itertools import combinations, product

from sympy import I, Matrix, Rational, eye, expand, kronecker_product, zeros

from check_blocks import require
from check_nuclear import action


def simplify_matrix(a):
    return a.applyfunc(expand)


def mask(xs):
    return sum(1 << x for x in xs)


def one_body(indices, count, value):
    """Second quantize an orbital matrix by exterior-basis actions."""
    subsets = [mask(s) for s in combinations(indices, count)]
    index = {s: i for i, s in enumerate(subsets)}
    matrix = zeros(len(subsets))
    for col, s in enumerate(subsets):
        for i, j in product(indices, repeat=2):
            v = value(i, j)
            if v:
                t, sign = action(action((s, 1), 1 << j, False), 1 << i, True)
                if sign:
                    matrix[index[t], col] += sign*v
    return matrix


def minors(u, subsets):
    return Matrix([[expand(u.extract(x, y).det()) for y in subsets]
                   for x in subsets])


def test_sector(seed):
    n, k = 6, 3
    labels, occ, vir = range(n), range(k), range(k, n)
    pairs_p = list(combinations(vir, 2))
    pairs_h = list(combinations(occ, 2))
    doubles = list(product(pairs_p, pairs_h))
    basis = list(combinations(labels, k))
    address = {mask(x): i for i, x in enumerate(basis)}

    # Rank-one unitary, with no choice of real phases imposed on entries.
    v = Matrix([1 + (x+seed) % 3 + I*((2*x+seed) % 5-2) for x in labels])
    u = simplify_matrix(eye(n)-(1+I)*v*v.H/expand(v.dot(v.conjugate())))
    require(simplify_matrix(u.H*u) == eye(n), "complex orbital rotation")
    h = Matrix(n, n, lambda x, y: (2*x+1)*(2*y+1)+(x-y)*I + int(x == y)*seed)
    w = Matrix(n, n, lambda x, y: Rational(1, 1+abs(x-y)))
    require(w.is_positive_definite, "positive interaction form")
    coupling = Rational(1, 5+seed)
    physical = one_body(labels, k, lambda i, j: h[i, j])
    for a, x in enumerate(basis):
        physical[a, a] += coupling*sum(w[p, q] for p, q in combinations(x, 2))
    change = minors(u, basis)
    full = simplify_matrix(change.H*simplify_matrix(physical*change))
    require(full == full.H, "physical matrix is Hermitian")
    det = address[mask(occ)]
    double_map = zeros(len(basis), len(doubles))
    for col, (p, hole) in enumerate(doubles):
        state = action((mask(occ), 1), mask(hole), False)
        final, phase = action(state, mask(p), True)
        double_map[address[final], col] = phase
    require(double_map.T*double_map == eye(len(doubles)), "ordered isometry")

    transition = Matrix(n, n*n, lambda x, j:
                        expand(u[x, j//n].conjugate()*u[x, j % n]))
    forms = simplify_matrix(transition.T*simplify_matrix(w*transition))

    def coulomb(a, b, c, d):
        return forms[n*a+c, n*b+d]

    def pair(p, q):
        i, j = p
        a, b = q
        return coulomb(i, j, a, b)-coulomb(i, j, b, a)

    one = simplify_matrix(u.H*h*u)
    fock = Matrix(n, n, lambda a, b: one[a, b]+coupling*sum(
        coulomb(a, i, b, i)-coulomb(a, i, i, b) for i in occ))
    ground = sum(one[i, i] for i in occ)+coupling*sum(pair(s, s) for s in pairs_h)
    require(full[det, det] == ground, "determinant energy")
    offdiag = coupling*Matrix([pair(p, q) for p, q in doubles])
    require(double_map.T*full[:, det] == offdiag, "double excitation source")

    pp = Matrix([[pair(p, q) for q in pairs_p] for p in pairs_p])
    hh = Matrix([[pair(p, q) for q in pairs_h] for p in pairs_h])
    sector = (kronecker_product(one_body(vir, 2, lambda a, b: fock[a, b])
                                +coupling*pp, eye(len(pairs_h)))
              +kronecker_product(eye(len(pairs_p)), coupling*hh.conjugate()
                                 -one_body(occ, 2, lambda i, j: fock[j, i])))
    parts = {(a, b): one_body(vir, 2, lambda x, y: int((x, y) == (a, b)))
             for a, b in product(vir, repeat=2)}
    holes = {(i, j): one_body(occ, 2, lambda x, y: int((x, y) == (i, j)))
             for i, j in product(occ, repeat=2)}
    mixed = zeros(len(doubles))
    for (a, b), particle in parts.items():
        for (i, j), hole in holes.items():
            value = -coulomb(a, j, b, i)+coulomb(a, j, i, b)
            mixed += value*kronecker_product(particle, hole)
    sector += coupling*mixed
    exact = double_map.T*full*double_map-ground*eye(len(doubles))
    require(sector == exact, "entire centered two-particle/two-hole block")
    require(mixed != zeros(len(doubles)) and hh != hh.conjugate()
            and sector != sector.conjugate(), "mixed and transpose terms exercised")

    # Particle-hole exchange is exactly the Coulomb pairing of transitions.
    ph = list(product(vir, occ))
    transition_ph = Matrix(n, len(ph), lambda x, j:
                           transition[x, n*ph[j][1]+ph[j][0]])
    exchange = Matrix([[coulomb(a, j, i, b) for b, j in ph] for a, i in ph])
    require(simplify_matrix(transition_ph.H*w*transition_ph) == exchange,
            "exchange transition, including complex conjugation")


    # Four non-orthogonal transitions with repeated labels. Include all
    # opposite-group pairs and check a normalized trial matrix element.
    columns = [0, 2, 4, 5]
    projected = u.extract(labels, columns)

    def coords(i, j, pairs):
        return Matrix([expand(projected.extract(p, (i, j)).det()) for p in pairs])

    xi = zeros(len(doubles), 1)
    coupling_sum = 0
    bare_pairs = Matrix([[pair(p, q) for q in pairs_h] for p in pairs_p])
    for i, j in product((0, 1), (2, 3)):
        p, q = coords(i, j, pairs_p), coords(i, j, pairs_h)
        xi += kronecker_product(p, q.conjugate())
        coupling_sum += expand((p.H*bare_pairs*q)[0, 0])
    xi = simplify_matrix(xi)
    psi = double_map*xi
    source = expand((psi.H*full[:, det])[0])
    require(source == coupling*coupling_sum, "nonorthogonal superposition source")
    require(source != 0, "source has nonzero overlap")
    cost = expand((xi.H*sector*xi)[0])
    norm = expand((xi.H*xi)[0])
    require(cost.is_real and norm > 0, "real centered energy")
    trial_c = Rational(1, 19)
    trial = simplify_matrix(eye(len(basis))[:, det]-trial_c*psi)
    numerator = expand((trial.H*full*trial)[0])
    denominator = expand((trial.H*trial)[0])
    require(denominator == 1+trial_c**2*norm, "normalization")
    require(numerator-ground*denominator ==
            -trial_c*(source+source.conjugate())+trial_c**2*cost,
            "centered trial energy")
    return len(doubles)**2, len(doubles)


def scales():
    # Lower endpoint q=L^{-t}. Every tested exponent is affine in t.
    for t in [F(0), F(1, 40)]:
        centres = 3-3*t
        transitions = centres+2*t
        pairs = centres+4*t
        require(transitions == 3-t and pairs == 3+t, "packet counts")
        require(pairs-4-t == -1 and pairs-2-t == 1,
                "linear source and quadratic cost per scale")
        require(-3+5*t <= -1+2*t, "Duhamel remainder with four moments")
        require(1+t <= transitions-2+4*t, "summed Pauli errors")
        require(-F(1, 2)+4*t <= -F(2, 5), "relative Coulomb loss")
        require(pairs-F(9, 4) < 1, "direct potential error")
        require(pairs-3 < 1 and transitions+4*t-3 < 1,
                "pair cost including repeated spectators")
        require(pairs-4 < 0, "normalization loss")
        require(-2-1 == -4+1 == -3 and 6-3 == 3, "physical gain")
    for m in (1, 2, 7, 31):
        labels = [(centre, sign, j) for centre in range(3)
                  for sign in (-1, 1) for j in range(m)]
        pairs = [(i, j) for i, j in product(labels, repeat=2)
                 if i[0] == j[0] and (i[1], j[1]) == (1, -1)]
        require(len(pairs) == 3*m*m and
                all(sum(x in pair for pair in pairs) == m for x in labels),
                "opposite-cap repeated indices")
        require(len({(i, j) for i, j in pairs}) == len(pairs),
                "distinct spectator pairs")
        require(sum(sum(i == a for i, j in pairs)**2 for a in labels)
                == 3*m**3, "grouped exchange count")
    for size in range(1, 20):
        L = 2**(40*size)
        q = F(1, 2**size)
        trial, K = F(1, 16*L*L), size
        # Example constants c=1, C=4. No claim about their physical values.
        change = (-2*trial*K/L+4*trial**2*K*L)/(1+trial**2*4*L**3/q)
        require(change <= -F(K, 16*L**3), "signed variational gain")


def main():
    tests = [test_sector(seed) for seed in (1, 2)]
    print(f"PASS  {sum(a for a, _ in tests)} complex centered Hamiltonian entries "
          f"and {sum(b for _, b in tests)} double-excitation sources")
    scales()
    print("PASS  spectator multiplicities, transfer powers and normalized gains")


if __name__ == "__main__":
    main()
