"""Exact finite tests for Conditional-Response.tex.

Occupation-basis matrices and independent cofactor formulas below are over
the Gaussian rationals. They do not check estimates in continuum space.
"""
from fractions import Fraction as F
from math import prod
from random import Random

from sympy import I, Matrix, Rational as Q, diag, eye, zeros

N = 4
D = 2**N


def clean(a):
    return a.applyfunc(lambda z: z.expand())


def car(i):
    a = zeros(D)
    for state in range(D):
        if state & (1 << i):
            sign = (-1)**bin(state & ((1 << i)-1)).count("1")
            a[state ^ (1 << i), state] = sign
    return a


ops = [car(i) for i in range(N)]


def ann(v):
    return sum((z.conjugate()*a for z, a in zip(v, ops)), zeros(D))


def remove(seq):
    a = eye(D)
    for v in seq:
        a = clean(ann(v)*a)
    return a


def second(w):
    return sum((w[i, k]*ops[i].H*ops[k] for i in range(N) for k in range(N)),
               zeros(D))


def expect(state, op):
    return (state*op).trace().expand()


def covariance(state):
    return Matrix(N, N, lambda i, k: expect(state, ops[k].H*ops[i]))


def law(rotation, probabilities):
    # Independent Bernoulli occupations, followed by a one-body rotation.
    state = zeros(D)
    for s in range(D):
        cols = [i for i in range(N) if s & (1 << i)]
        ket = eye(D)[:, 0]
        for i in reversed(cols):
            ket = clean(ann(rotation[:, i]).H*ket)
        prob = prod(p if i in cols else 1-p for i, p in enumerate(probabilities))
        state += prob*ket*ket.H
    return clean(state)


def derivative(m, b):
    total = 0
    for i in range(m.rows):
        a = m.copy()
        a[i, :] = b[i, :]
        total += a.det()
    return total.expand()


def tests():
    e = eye(N)
    r = diag(Matrix([[3, 4*I], [4*I, 3]])/5,
             Matrix([[5, 12], [-12, 5]])/13)
    r = clean(r*diag(1, Matrix([[8, 15*I], [15*I, 8]])/17, 1))
    assert clean(r.H*r) == e
    poles = [diag(1, 3, 4, 7), clean(r.H*diag(4, 0, 2, 7)*r), eye(N)]
    states = []
    for p in [[1, Q(3, 5), 0, Q(1, 7)], [Q(1, 5), Q(1, 3), Q(2, 9), Q(1, 2)],
              [1, 0, 1, 0]]:
        state = law(r, p)
        assert covariance(state) == clean(r*diag(*p)*r.H)
        states.append((state, True))
    # Entangled two-electron state. It has no fixed orbital occupations.
    psi = 3*eye(D)[:, 3]+4*I*eye(D)[:, 12]
    states.append((clean(psi*psi.H/25), False))
    rng = Random(913)
    count = exact = connected = coincident = 0
    for w in poles:
        dw = second(w)
        for state, wick in states:
            g = covariance(state)
            assert expect(state, dw) == (w*g).trace().expand()
            m = dw - expect(state, dw)*eye(D)
            h = clean(g*w*g)
            for j in range(1, N+1):
                for case in range(4):
                    def inputs():
                        return [Matrix([rng.randint(-1, 1)+I*rng.randint(-1, 1)
                                        for _ in range(N)]) for _ in range(j)]
                    u, v = inputs(), inputs()
                    if case == 0:
                        u, v = [e[:, i] for i in range(j)], [e[:, i] for i in range(j)]
                    if case == 1 and j > 1:
                        u[1] = u[0]
                    if case == 2:
                        u = v[::-1]
                    a, c, b = remove(u), remove(u[:-1]), remove(v)
                    va = clean(b.H*m*a)
                    x = ann(u[-1])
                    right = -b.H*ann(w*u[-1])*c + (-1)**j*x*b.H*m*c
                    for k in range(j):
                        right += ((-1)**(j-k-1)*(u[-1].H*v[k])[0].expand()
                                  * remove(v[:k]+v[k+1:]).H*m*c)
                    assert clean(va-right) == zeros(D)
                    count += 1
                    gu = clean(Matrix.hstack(*u).H*g*Matrix.hstack(*v))
                    hu = clean(Matrix.hstack(*u).H*h*Matrix.hstack(*v))
                    diff = expect(state, va)+derivative(gu, hu)
                    if wick:
                        assert expect(state, b.H*a) == gu.det().expand()
                        assert diff.expand() == 0
                        exact += 1
                    elif diff.expand() != 0:
                        connected += 1
                    if case == 1 and j > 1:
                        assert va == zeros(D)
                        assert derivative(gu, hu) == 0
                        coincident += 1
            # Reconstruct the integrated ordered pair directly from occupations.
            if w.is_diagonal():
                number = [op.H*op for op in ops]
                for i in range(N):
                    direct = sum(w[k, k]*(expect(state, number[i]*number[k])
                                           -int(k == i)*g[i, i]-g[i, i]*g[k, k])
                                 for k in range(N))
                    assert direct.expand() == expect(state, ops[i].H*m*ops[i])
    assert connected and coincident
    print(f"PASS {count} signed field identities, {exact} quasi-free tests,"
          f" {coincident} repeated inputs, {connected} nonzero connected entries")


def sums():
    # Z=2^(180k) ensures b,w,a_Z and the dyadic majorants use exact powers.
    # Round each fractional exponent upward before summing the two majorants.
    cases = 0
    for k in range(1, 41):
        log_z = 180*k
        b_log, w_log = 135*k, 120*k
        power = lambda a: F(2)**a
        b, a, w = power(-b_log), power(-156*k), power(-w_log)
        first, weighted = b, b*power(-(b_log//2))
        for h in range(0, b_log+1):
            variable = power(-log_z+((h+2)//3 if h >= w_log else (h+w_log+5)//6))
            first += a+variable
            weighted += (a+variable)*power(-(h//2))
            cases += 1
        assert first <= 20*b and weighted <= 20*a
        assert w**9 == b**8
        assert power(-160*k) < a < b < w
    intervals = [(135, 140), (3080, 3370), (2250, 2820)]
    assert min(lo for lo, hi in intervals) > 0
    assert intervals[1][0]-intervals[2][1] == 260
    assert intervals[1][1]-intervals[2][0] == 1120
    print(f"PASS {cases} dyadic majorants and displacement arithmetic")


if __name__ == "__main__":
    tests()
    sums()
