"""Finite checks for Measured-Modes.tex. SymPy and mpmath only.

The occupation sums use the minors of an odds operator. The prediction
uses the covariance, independently of the spectator summation. The
numerical inequalities are illustrative tests of the norm arguments.
"""
from itertools import combinations
from random import Random

import mpmath as mp
import sympy as sp


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def idem(a, b, message):
    require((a-b).applyfunc(sp.cancel).is_zero_matrix, message)


def all_sets(idx):
    for r in range(len(idx)+1):
        yield from combinations(idx, r)


def random_complex(rng, n, p):
    return sp.Matrix(n, p, lambda i, j:
                     rng.randrange(-2, 3)+sp.I*rng.randrange(-2, 3))


def exact_tests():
    n = 6
    rng = Random(12612020)
    unit = sp.eye(n)
    columns = determinants = trials = 0
    for sample in range(4):
        L = random_complex(rng, n, 3)
        a = (L*L.H+2*unit).expand()/50
        # Odds a give covariance b. Indices are zero based here.
        b = (unit-(unit+a).inv()).applyfunc(sp.cancel)
        denom = (unit+a).det().expand()
        for active in [(0, 1), (1, 3), (0, 3, 4)]:
            retained = list(active)
            q = [i for i in range(n) if i not in retained]
            P = sp.diag(*(int(j in active) for j in range(n)))
            # Spectator probability and the normalized conditioned matrix.
            inside = a.extract(active, active)
            q0 = (sp.eye(len(active))+inside).det().expand()/denom
            D = unit-b+b*P
            require(sp.cancel(q0-D.det()) == 0, "outside vacuum determinant")
            mass = sp.Integer(0)
            for S in all_sets(active):
                mass += a.extract(S, S).det().expand()/denom
            require(sp.cancel(q0-mass) == 0, "outside vacuum by direct summation")
            cov = (inside*(sp.eye(len(active))+inside).inv()).applyfunc(sp.cancel)
            one = sp.zeros(len(active))
            for i, r in enumerate(active):
                for j, s in enumerate(active):
                    for J in all_sets([k for k in active if k not in (r, s)]):
                        one[i, j] += a.extract((r, *J), (s, *J)).det().expand()
            idem(one/(denom*q0), cov, "conditioned covariance")
            # Independent selection of both input slots, including test pairs
            # overlapping the spectator space or disjoint from that space.
            U = (D.inv()*b).applyfunc(sp.cancel)
            for first, second in combinations(range(n), 2):
                coeff = sp.zeros(len(q))
                for i, j in combinations(range(len(q)), 2):
                    c, d = q[i], q[j]
                    terms = sp.Integer(0)
                    for J in all_sets([w for w in active if w not in (first, second)]):
                        # Use the determinant with precisely the displayed
                        # order of the inserted particles, before the spectators.
                        terms += a.extract((c, d, *J), (first, second, *J)).det().expand()
                    pred = U[c, first]*U[d, second]-U[c, second]*U[d, first]
                    require(sp.cancel(terms/denom-q0*pred) == 0, "column identity")
                    coeff[i, j], coeff[j, i] = terms, -terms
                    determinants += 1
                require(coeff.rank() <= 2, "wedge rank")
                columns += 1
            occ = sum(b[i, i] for i in q)
            double = sum(b.extract(S, S).det().expand() for S in combinations(q, 2))
            direct = sum(a.extract(S, S).det().expand()/denom
                         for S in all_sets(list(range(n))) if len(set(S) & set(q)) >= 2)
            require(0 <= direct <= double <= occ**2/2, "double occupancy")
            require(0 <= 1-q0 <= occ, "vacuum probability")
            trials += 1
    return trials, columns, determinants


def pair_cost():
    """Bound a general pair annihilator on each finite count sector."""
    rng = Random(1653)
    tests = 0
    n = 7
    Q = {1, 2, 4, 5, 6}
    ij = list(combinations(sorted(Q), 2))
    for k in range(2, n+1):
        s = list(combinations(range(n), k))
        t = {w: i for i, w in enumerate(combinations(range(n), k-2))}
        for _ in range(9):
            w = random_complex(rng, len(ij), 1)
            state = random_complex(rng, len(s), 1)
            v = sp.zeros(len(t), 1)
            mass = 0
            for occ, coef in zip(s, state):
                mass += len(set(occ) & Q)*(coef*coef.conjugate()).expand()
                for (i, j), c in zip(ij, w):
                    if i in occ and j in occ:
                        rest = tuple(a for a in occ if a not in (i, j))
                        sign = (-1)**(occ.index(i)+occ.index(j)-1)
                        v[t[rest]] += (sign*c.conjugate()*coef).expand()
            require((v.H*v)[0].expand() <= mass*(w.H*w)[0].expand(), "annihilator")
            tests += 1
    return tests


def norm_tests():
    mp.mp.dps = 70
    rng = Random(7742)
    tol = mp.mpf("1e-50")

    def norm1(A):
        return sum(mp.svd(A, compute_uv=False))

    def matrix(d):
        return mp.matrix([[mp.mpc(rng.randrange(-5, 6), rng.randrange(-5, 6))
                           for _ in range(d)] for _ in range(d)])

    for i in range(24):
        d, k = i % 5+3, i % 2+1
        Y, S = matrix(d), matrix(d)
        X = Y+Y.H
        X = X/norm1(X)
        M = S*S.H + mp.eye(d)
        M = M/sum(M[j, j].real for j in range(d))
        a, b = X[:k, :k], X[k:, :k]
        require(norm1(X)**2+tol >= norm1(a)**2+norm1(b)**2, "column norm")
        ev, U = mp.eighe(X)
        T = U*mp.diag([int(e > 0) for e in ev])*U.H
        m = sum((T*M)[j, j].real for j in range(d))
        for t in [mp.mpf(1)/5, mp.mpf(1)/23, mp.mpf("1e-16")]:
            require(norm1(X+t*M)+tol >= norm1(X)+(2*m-1)*t, "positive test")
    return 24, 72


if __name__ == "__main__":
    print("Exact vacuum laws, wedge columns and entries:", *exact_tests())
    print("Exact pair annihilation bounds:", pair_cost())
    print("Column norm and positive projection tests:", *norm_tests())
