"""Independent finite checks for Mode-Response. Requires SymPy and mpmath.

Moment insertions are assembled by complementary minors. Density inversion
is performed in an occupation basis, without any inverse resolvent formula.
No numerical calculation here estimates an actual atomic ground state.
"""
from itertools import combinations
from random import Random

import mpmath as mp
import sympy as sp


def require(ok, what):
    if not ok:
        raise ValueError(what)


def labels(n, k):
    return tuple(combinations(range(n), k))


def parity(left, right):
    return (-1)**sum(a > b for a in left for b in right)


def minor(a, i, j):
    return a.extract(i, j).det()


def exterior(a, k):
    ix, jx = labels(a.rows, k), labels(a.cols, k)
    return sp.Matrix([[minor(a, i, j) for j in jx] for i in ix])


def wedge(a, b):
    return exterior(a.row_join(b), 2)


def density_from_moments(moments):
    n = len(moments)-1
    ids = [{lab: i for i, lab in enumerate(labels(n, k))} for k in range(n+1)]
    out = []
    for k in range(n+1):
        sector = sp.zeros(len(ids[k]))
        for i, r in ids[k].items():
            for j, c in ids[k].items():
                rest = sorted(set(range(n))-set(i)-set(j))
                for d in range(len(rest)+1):
                    for spectator in combinations(rest, d):
                        left = ids[k+d][tuple(sorted(i+spectator))]
                        right = ids[k+d][tuple(sorted(j+spectator))]
                        sector[r, c] += ((-1)**d*parity(i, spectator)*parity(j, spectator)
                                         * moments[k+d][left, right])
        out.append(sector)
    return out


def law(a):
    return density_from_moments([exterior(a, k) for k in range(a.rows+1)])


def insertion(c, q, degree):
    n = c.rows
    ids = {lab: i for i, lab in enumerate(labels(n, degree))}
    moments = []
    for k in range(n+1):
        all_k = labels(n, k)
        moment = sp.zeros(len(all_k))
        for i, first in enumerate(all_k):
            for j, second in enumerate(all_k):
                for left in combinations(first, degree):
                    rem_left = tuple(t for t in first if t not in left)
                    for right in combinations(second, degree):
                        rem_right = tuple(t for t in second if t not in right)
                        moment[i, j] += (parity(left, rem_left)*parity(right, rem_right)
                                         * q[ids[left], ids[right]]
                                         * minor(c, rem_left, rem_right))
        moments.append(moment)
    return density_from_moments(moments)


def random_matrix(rng, rows, cols):
    return sp.Matrix(rows, cols, lambda i, j: rng.randint(-3, 3))


def density_columns():
    n = 5
    rng = Random(798249)
    unit = sp.eye(n)
    c = (2*unit+sp.ones(n))/11
    resolvent = (unit-c).inv()
    q0 = (unit-c).det()
    odds = resolvent-unit
    require(law(c)[2] == q0*exterior(odds, 2), "two-particle Janossy block")
    left = exterior(unit-c, 2)
    for _ in range(4):
        u, v, x, y = [random_matrix(rng, n, 1) for _ in range(4)]
        d1, d2 = u*x.T, v*y.T
        col = wedge(u, v)*wedge(x, y).T
        pp, pm, mp_, mm = [law(c+s*d1+t*d2) for s, t in ((1, 1), (1, -1),
                                                           (-1, 1), (-1, -1))]
        # Every minor is separately affine for the two rank-one changes.
        for k, expected in enumerate(insertion(c, col, 2)):
            require((pp[k]-pm[k]-mp_[k]+mm[k])/4 == expected, "mixed derivative")
        for k, expected in enumerate(insertion(c, d1, 1)):
            require((pp[k]+pm[k]-mp_[k]-mm[k])/4 == expected, "first derivative")
    checked = 0
    for _ in range(4):
        q = random_matrix(rng, 10, 10)
        k = random_matrix(rng, n, n)
        block = insertion(c, q, 2)[2]-insertion(c, k, 1)[2]
        for i, j in labels(n, 2):
            a, b = (unit-c)[:, i], (unit-c)[:, j]
            residual = block*wedge(a, b)-q0*exterior(resolvent, 2)*q*wedge(unit[:, i], unit[:, j])
            # Scalar tests annihilating both fixed one-body output factors.
            basis = sp.Matrix.hstack(*(odds*a).row_join(odds*b).T.nullspace())
            require(exterior(basis.T, 2)*residual == sp.zeros(3, 1), "rank remainder")
            weighted = left*block*wedge(a, b)-q0*q*wedge(unit[:, i], unit[:, j])
            require(left*residual == weighted, "pre- and post-weight factors")
            checked += 1
    print(f"occupation inversion: 4 exact mixed and first derivatives, {checked} free columns")


def outside_and_deficit():
    rng = Random(36287)
    n, r = 5, 3
    p = sp.diag(1, 1, 1, 0, 0)
    p2 = exterior(p, 2)
    c = p*(2*sp.eye(n)+sp.ones(n))*p/11
    t = random_matrix(rng, 10, 10)
    q = -t*p2-p2*t.T
    k = random_matrix(rng, n, n)
    k += k.T
    blocks = [u-v for u, v in zip(insertion(c, q, 2), insertion(c, k, 1))]
    kept = [sp.zeros(len(labels(r, d))) for d in range(r+1)]
    trace, op, frob = mp.mpf(0), mp.mpf(0), mp.mpf(0)
    for d, block in enumerate(blocks):
        basis = labels(n, d)
        outside = [tuple(t for t in lab if t >= r) for lab in basis]
        high = [i for i, lab in enumerate(outside) if len(lab) >= 2]
        low = sorted(set(range(len(basis)))-set(high))
        require(block.extract(high, high) == sp.zeros(len(high)), "outside diagonal")
        frob += as_mp(sum(x*x for x in block.extract(high, low)))
        for i, ij in enumerate(basis):
            count = len(ij)-len(outside[i])
            rank = labels(r, count)
            for j, kl in enumerate(basis):
                if outside[i] == outside[j]:
                    kept[count][rank.index(ij[:count]), rank.index(kl[:count])] += block[i, j]
        eig = spectrum(block)
        trace += mp.fsum(abs(z) for z in eig)
        op = max(op, max(abs(z) for z in eig))
    restricted = mp.fsum(abs(z) for block in kept for z in spectrum(block))
    require(frob > 0 and trace-restricted >= frob/(2*op), "trace deficit")
    require(sum(a.trace() for a in blocks) == 0, "total signed trace")
    print("outside sectors: 6 exact diagonal zeros, actual trace loss",
          mp.nstr(trace-restricted, 7), "lower bound", mp.nstr(frob/(2*op), 7))


def as_mp(x):
    return mp.mpf(str(sp.N(x, mp.mp.dps+2)))


def spectrum(a):
    m = mp.matrix([[as_mp(x) for x in row] for row in a.tolist()])
    return mp.eigsy(m, eigvals_only=True)


def slice_extension():
    z = 100
    delta = sp.Rational(1, 2)
    p = sp.eye(6)[:3, :]
    g = sp.zeros(6)
    rot = sp.Matrix([[3, -4], [4, 3]])/5
    for i, (a, b) in enumerate(((0, sp.Rational(1, 250)),
                                (sp.Rational(1, 20), sp.Rational(1, 15)),
                                (sp.Rational(1, 5), sp.Rational(1, 4)))):
        sub = rot*sp.diag(a, b)*rot.T
        for j, row in enumerate((i, i+3)):
            for k, col in enumerate((i, i+3)):
                g[row, col] = sub[j, k]
    gp = p*g*p.T
    g0 = sp.diag(gp[0, 0], 0, 0)
    u = p.copy()
    for i in (1, 2):
        u[i, i+3] = g[i, i+3]/gp[i, i]
    require((g-u.T*(gp-g0)*u).is_positive_semidefinite, "Schur majorization")
    require((delta**2*sp.eye(3)-(u-p)*(u-p).T).is_positive_semidefinite, "rotation bound")
    require(z*g0.trace() <= delta, "small slice bound")
    failures = 0
    for w in (sp.Matrix([0, 0, 0]), sp.Matrix([1, 1, 1]), sp.Matrix([2, -1, 1])):
        b = w*w.T/20
        naive = g+p.T*(b-gp)*p
        corrected = g+u.T*(b-gp+g0)*u
        failures += int(naive.is_positive_semidefinite is False)
        require(corrected.is_positive_semidefinite and
                (sp.eye(6)-corrected).is_positive_semidefinite, "lifted covariance")
        require(p*corrected*p.T == b+g0, "extension increment")
    require(failures > 0, "boundary covariance example")
    print(f"spectral slices: 3 exact lifts, {failures} failures of extension by zero")


def shell():
    r = sp.Symbol("r", positive=True)
    potential = (1-r**2)**4
    density = -sp.diff(r**2*sp.diff(potential, r), r)/r**2
    mean = sp.integrate(density*r**2, (r, 0, 1))
    energy = sp.integrate(density*potential*r**2, (r, 0, 1))
    grad = sp.integrate(sp.diff(potential, r)**2*r**2, (r, 0, 1))
    require(mean == 0 and energy == grad and energy > 0, "Newton test")
    print("Newton radial test: mean zero, positive reduced energy", energy)


if __name__ == "__main__":
    mp.mp.dps = 70
    shell()
    density_columns()
    outside_and_deficit()
    slice_extension()
