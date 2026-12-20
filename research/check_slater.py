"""Finite tests for Slater-Mixtures.tex. Uses exact SymPy arithmetic.

In check_mixture the occupation probabilities and matrix entries are
formed from covariance odds. The predicted correction uses factorial
moments and occupation inversion, with no odds in the inserted term.
"""
from itertools import combinations, product
from random import Random

import sympy as sp
from check_mode import density_from_moments, insertion, labels, wedge, exterior

RNG = Random(331733)


def require(x, reason):
    if not x:
        raise ValueError(reason)


def equal(x, y, reason):
    require((x-y).applyfunc(sp.expand).is_zero_matrix, reason)


def random_complex(n, k):
    return sp.Matrix(n, k, lambda i, j: RNG.randint(-2, 2)+sp.I*RNG.randint(-2, 2))


def hs2(X):
    return sum((x*x.conjugate()).expand() for x in X)


def spectator():
    count = zeros = 0
    for m in range(4):
        for run in range(6):
            n = m+6
            free = [0, 1, 2, 3, 4, 5]
            spectators = list(range(6, n))
            D, E, T = (sp.zeros(4) for _ in range(3))
            V = sp.zeros(6, 1)
            for k in range(5):
                w = random_complex(n, m+2)
                if k == 0:
                    w[0, :] = sp.zeros(1, m+2)
                norm = (w.H*w).expand().det().expand()
                require(norm > 0, "test determinant")
                weight = sp.Rational(k+1, 15)/norm

                def entry(i, j):
                    return w.extract([i, j]+spectators, range(m+2)).det().expand()
                a = entry(0, 1)
                x = sp.Matrix([entry(0, j) for j in free[2:]])
                y = sp.Matrix([entry(1, j) for j in free[2:]])
                z = sp.Matrix([entry(i, j) for i, j in combinations(free[2:], 2)])
                equal(a*z, wedge(x, y), "spectator relation")
                V += weight*a.conjugate()*z
                D += weight*x*x.H
                E += weight*y*y.H
                if a != 0:
                    T += weight*sp.cancel(a.conjugate()/a)*x*y.T
                else:
                    zeros += 1
                count += 1
            skew = sp.Matrix([T[i, j]-T[j, i] for i, j in combinations(range(4), 2)])
            equal(skew, V, "complex phase after mixing")
            require(hs2(T)**2 <= hs2(D)*hs2(E), "matrix Schwarz")
            require(hs2(V) <= hs2(D)+hs2(E), "vector estimate")
    return count, zeros


def polar():
    count = 0
    for n in range(3, 7):
        for _ in range(4):
            u, v, p, q = [random_complex(n, 1) for _ in range(4)]
            x, y = wedge(u, v), wedge(p, q)
            s = sp.zeros(len(x))
            for z, t in product([1, -1, sp.I, -sp.I], repeat=2):
                w = wedge(u+z*p, v+t*q).expand()
                s += z*t*w*w.H
            equal(s, 16*x*y.H, "complex polarization")
            count += 1
    return count


def odds_law(B):
    A = sp.eye(B.rows)-B
    K = (A.inv()-sp.eye(B.rows)).applyfunc(sp.cancel)
    return [(A.det()*exterior(K, j)).expand() for j in range(B.rows+1)]


def check_mixture():
    count = 0
    for n in [3, 4, 5]:
        # Off-diagonal complex entries. Spectrum lies in [1/4, 1/2].
        u = random_complex(n, 1)
        g = sp.eye(n)/4+(u*u.H/(4*hs2(u))).expand()
        base = odds_law(g)
        equal(base[1], density_from_moments(
            [exterior(g, k) for k in range(n+1)])[1], "normalization")
        unit = sp.eye(n)
        for i, j in [(0, 1), (1, n-1)]:
            leg = wedge(unit[:, i], unit[:, j])
            pred = insertion(g, leg*leg.H, 2)
            for sign in [1, -1]:
                k = sp.diag(*(int(a == i)+sign*int(a == j) for a in range(n)))
                require(g*k != k*g, "noncommuting test")
                t = sp.Rational(1, 8)
                left = odds_law(g+t*k)
                right = odds_law(g-t*k)
                for d in range(n+1):
                    equal(left[d]+right[d], 2*(base[d]+sign*t**2*pred[d]),
                          "second exterior insertion")
                    count += 1
    return count


def budget():
    count = 0
    for m in range(1, 300):
        # b_i=c_i^11 so the proposed allocation can be tested over rationals.
        c = [RNG.randint(1, 40) for _ in range(RNG.randint(1, 31))]
        B = sum(t**6 for t in c)
        ls = [m*t**6//B for t in c]
        require(sum(ls) <= m, "dimension")
        for t, j in zip(c, ls):
            require((t**11)**6*m**5 <= (t**6)**6*(1+j)**5*B**5, "cost")
            count += 1
    return count


if __name__ == "__main__":
    print("Spectator contractions and singular cases:", *spectator())
    print("Complex pair polarizations:", polar())
    print("Signed mixture sector comparisons:", check_mixture())
    print("Exact column budget tests:", budget())
