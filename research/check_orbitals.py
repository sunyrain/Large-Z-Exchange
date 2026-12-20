"""Independent finite checks for Natural-Orbitals.tex. Requires SymPy.

A finite fermionic system with a diagonal pair interaction is built from
occupation-basis creation and annihilation matrices. The stationary matrix
is a polynomial of the full Hamiltonian, with a complex one-body part.
No approximation to a physical many-electron ground state is made.
"""
from itertools import combinations, product
from random import Random

import sympy as sp


def require(ok, label):
    if not ok:
        raise ValueError(label)


def simple(matrix):
    return matrix.applyfunc(sp.expand)


def equal(x, y, label):
    require(simple(x-y) == sp.zeros(x.rows, x.cols), label)


def comm(a, b):
    return a*b-b*a


def signs(dim, count):
    basis = tuple(combinations(range(dim), count))
    lower = tuple(combinations(range(dim), count-1))
    result = [sp.zeros(len(lower), len(basis)) for _ in range(dim)]
    for j, lab in enumerate(basis):
        for k, mode in enumerate(lab):
            dest = lower.index(lab[:k]+lab[k+1:])
            result[mode][dest, j] = (-1)**k
    return result


def vector(rng, size):
    return sp.Matrix([rng.randint(-2, 2)+sp.I*rng.randint(-3, 3) for _ in range(size)])


def summatrices(terms, n):
    return sum(terms, sp.zeros(n))


def many(h, w, coupling, count):
    n = h.rows
    basis = tuple(combinations(range(n), count))
    a = signs(n, count)
    free = summatrices((h[i, j]*a[i].H*a[j] for i, j in product(range(n), repeat=2)),
                       len(basis))
    diagonal = sp.diag(*(sum(w[i, j] for i, j in combinations(lab, 2)) for lab in basis))
    return free+coupling*diagonal


def minors(c, labels):
    return sp.Matrix([[c.extract(i, j).det() for j in labels] for i in labels])


def moment(rho, dim, count, degree):
    a = [signs(dim, count-d) for d in range(degree)]
    strings = {}
    for label in combinations(range(dim), degree):
        op = sp.eye(rho.rows)
        for j, mode in enumerate(label):
            op = a[j][mode]*op
        strings[label] = [(row, col, value) for (row, col), value in op.todok().items()]
    # Compute Tr(rho * right.H * left) directly from the signed partial permutations.
    entries = {(i, j): sp.expand(sum(rho[p, q]*a*b
                                    for r, p, a in left for s, q, b in right if r == s))
               for i, left in strings.items() for j, right in strings.items()}

    def entry(i, j):
        if len(set(i)) < degree or len(set(j)) < degree:
            return sp.S.Zero
        parity = sum(int(seq[x]) > int(seq[y]) for seq in (i, j) for x, y in combinations(range(degree), 2))
        return (-1)**parity*entries[tuple(sorted(i)), tuple(sorted(j))]

    return entry


def stationary(rho, h, w, coupling, count):
    dim = h.rows
    ids, pairs = range(dim), tuple(combinations(range(dim), 2))
    m1, m2, m3 = [moment(rho, dim, count, d) for d in (1, 2, 3)]
    g = sp.Matrix(dim, dim, lambda i, j: m1((i,), (j,)))
    m = sp.Matrix([[m2(i, j) for j in pairs] for i in pairs])
    require(g.trace() == count and m.trace() == sp.binomial(count, 2), "count conventions")
    h2 = many(h, w, sp.S.Zero, 2)
    interaction = sp.diag(*(w[i, j] for i, j in pairs))
    v1 = sp.Matrix(dim, dim, lambda i, j:
                   sum((w[i, k]-w[j, k])*m2((i, k), (j, k)) for k in ids))
    v2 = sp.Matrix([[sum((sum(w[i, k] for i in left)-sum(w[j, k] for j in right)) *
                         m3(left+(k,), right+(k,)) for k in ids)
                     for right in pairs] for left in pairs])
    equal(comm(h, g), -coupling*v1, "one-body stationary equation")
    equal(comm(h2, m), -coupling*(comm(interaction, m)+v2), "pair stationary equation")
    b = simple(m-minors(g, pairs))
    require(b != sp.zeros(len(pairs)) and v2 != sp.zeros(len(pairs)), "nontrivial test")
    # The centered difference is exact for the exterior square.
    mixed = (minors(g+v1, pairs)-minors(g-v1, pairs))/2
    equal(comm(h2, b), -coupling*(comm(interaction, m)+v2-mixed),
          "connected stationary equation")


def creation(h, w, coupling, v, count, rng):
    dim = h.rows
    before, after = many(h, w, coupling, count), many(h, w, coupling, count+1)
    a = signs(dim, count)
    c = [op.H for op in signs(dim, count+1)]
    number = [op.H*op for op in a]
    shift = summatrices((v[i]*c[i]*c[i].H for i in range(dim)), after.rows)
    g = vector(rng, dim)

    def create(x):
        return sum((s*op for s, op in zip(x, c)), sp.zeros(after.rows, before.rows))

    r = [summatrices(((w[i, j]-v[j])*number[j] for j in range(dim)), before.rows)
         for i in range(dim)]
    field = sum((g[i]*c[i]*r[i] for i in range(dim)), sp.zeros(after.rows, before.rows))
    result = (after-coupling*shift)*create(g)-create(g)*before-create(h*g)
    equal(result, coupling*(field-create(sp.diag(*v)*g)), "shifted creation equation")
    # Check the vector-valued CAR identity on unrelated complex columns.
    vectors = [vector(rng, before.rows) for _ in range(dim)]
    created = sum((c[i]*vectors[i] for i in range(dim)), sp.zeros(after.rows, 1))
    uncontracted = sum((x.H*x)[0] for x in vectors)
    crossed = sum(((a[j]*vectors[i]).H*(a[i]*vectors[j]))[0]
                  for i, j in product(range(dim), repeat=2))
    require(sp.expand((created.H*created)[0]-uncontracted+crossed) == 0,
            "vector-valued CAR identity")
    require(sp.expand(crossed) != 0, "nonzero exchange term")


def finite_models():
    rng = Random(193499)
    total = 0
    for dim, count in ((5, 3), (6, 3), (6, 4)):
        for _ in range(2):
            h = sp.Matrix.hstack(*(vector(rng, dim) for _ in range(dim)))
            h += h.H
            w = sp.Matrix(dim, dim, lambda i, j: rng.randint(1, 7))
            w += w.T
            v = [sp.Rational(rng.randint(1, 4), 3) for _ in range(dim)]
            coupling = sp.Rational(1, count)
            ham = many(h, w, coupling, count)
            state = simple((ham+3*sp.eye(ham.rows))**2)
            rho = state/state.trace()
            equal(comm(ham, rho), sp.zeros(ham.rows), "stationarity")
            stationary(rho, h, w, coupling, count)
            creation(h, w, coupling, v, count, rng)
            total += 1
    print(f"finite fermions: {total} exact complex stationary, connected, creation and CAR tests")


def regularity():
    r = sp.Symbol("r", positive=True)
    potential = (1-r**2)**4
    charge = -sp.diff(r**2*sp.diff(potential, r), r)/r**2
    # The inverse-square pole in the interaction gradient is locally
    # integrable in three dimensions. Compute the zero exterior moment and
    # the charge amplitude with a nonconstant radial diagonal multiplier.
    require(sp.integrate(charge*r**2, (r, 0, 1)) == 0, "Newton cancellation")
    c0 = sp.integrate(charge*potential*r**2, (r, 0, 1))
    c1 = sp.integrate(charge*potential*r**3, (r, 0, 1))
    require(c0 > 0 and c1 != 0, "nonconstant multiplier")
    print("radial pole array: reduced constant and linear corrections", c0, c1)


def cutoff_tests():
    x, y = sp.symbols("x y")
    chi = sum(sp.Rational(i+2, i+1)*x**i for i in range(12))
    for q in range(8):
        ext = sum(sp.diff(chi, x, k)*(sp.I*y)**k/sp.factorial(k) for k in range(q+2))
        derivative = (sp.diff(ext, x)+sp.I*sp.diff(ext, y))/2
        residual = sp.diff(chi, x, q+2)*(sp.I*y)**(q+1)/(2*sp.factorial(q+1))
        require(sp.expand(derivative-residual) == 0, "almost analytic derivative")
    tests = 0
    for m in range(1, 36):
        d = sum(2*(2*l+1)*((m-l)//2+1) for l in range(m+1))
        require(3*d == (m+1)*(m+2)*(m+3), "combined angular count")
        for a in range(1, 80):
            s = min(m, a)
            r = sp.Rational(a*s, 4)
            value = sp.Rational(16, s*s)+sp.Rational(4, m*m)+(2-sp.Rational(8*a, s))/r
            require(value <= 0, "bounded-band comparison")
            tests += 1
    print(f"spectral cutoff: 8 derivative orders, {tests} angular barriers, 35 exact ranks")


if __name__ == "__main__":
    regularity()
    cutoff_tests()
    finite_models()
