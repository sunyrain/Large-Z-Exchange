"""Finite examples for Nuclear-Correction.tex, using exact arithmetic.

The two independent realizations of finite quasi-free laws distinguish
transposition and adjoint conventions. No many-body asymptotics are tested.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

from sympy import I, Matrix, Rational as Q, diag, eye, zeros


def modes(n):
    return [tuple(i for i in range(n) if (k >> i) & 1) for k in range(2**n)]


def car(n):
    """Matrices of annihilators in increasing exterior order."""
    c = [zeros(2**n) for _ in range(n)]
    for k, s in enumerate(modes(n)):
        for j, i in enumerate(s):
            c[i][k ^ (1 << i), k] = (-1)**j
    return c


def det(m):
    return m.det(method="berkowitz").expand()


def clean(m):
    return m.applyfunc(lambda a: a.expand())


def law(C):
    """det(1-C) times all exterior powers of C/(1-C)."""
    d = eye(C.rows)-C
    a = clean(C*d.inv())
    return clean(det(d)*Matrix([[det(a.extract(x, y)) if len(x) == len(y) else 0
                                for y in modes(C.rows)] for x in modes(C.rows)]))


def deriv(c, b, parity):
    return c*b-(-1)**parity*b*c


def slope(at, h):
    """Exact at zero for polynomials of degree at most four."""
    return clean((at(-2*h)-8*at(-h)+8*at(h)-at(2*h))/(12*h))


def check_state():
    c = car(3)
    a = Matrix([1+I, 2, 1-I])
    u = eye(3)-2*a*a.H/(a.H*a)[0]
    C = clean(u*diag(Q(1, 4), Q(2, 5), Q(3, 4))*u.H)
    K = Matrix([[1, 2, 3*I], [2, -1, 1-I], [-3*I, 1+I, 2]])/16
    assert C != C.T and clean(C*K) != clean(K*C)
    rho = law(C)
    s = slope(lambda t: law(C+t*K), Q(1, 8))
    assert rho.trace() == 1 and s.trace() == 0 and s == s.H
    for i, j in product(range(3), repeat=2):
        assert (rho*c[i].H*c[j]).trace().expand() == C[j, i]
    for a, b in product(range(8), repeat=2):
        B = zeros(8)
        B[a, b] = 1
        p = (a.bit_count()+b.bit_count()) % 2
        test = zeros(8)
        for i, j in product(range(3), repeat=2):
            test += K[j, i]*deriv(c[j].H, deriv(c[i], B, p), 1-p)
        assert (rho*test).trace().expand() == s[b, a]
        if p == 0:
            # The least significant bit is the distinguished mode.
            sub = B[1::2, 1::2]-B[::2, ::2]
            block = zeros(8)
            for i, j in product(range(4), repeat=2):
                block[2*i, 2*j] = block[2*i+1, 2*j+1] = sub[i, j]
            assert deriv(c[0].H, deriv(c[0], B, 0), 1) == block
    print("Passed 64 density derivatives, 32 even blocks and nine moments.")


def letters(Ic, Ja):
    return [(True, i) for i in Ic]+[(False, j) for j in reversed(Ja)]


def images(M, c):
    a = [clean(sum((M[j, i].conjugate()*x for j, x in enumerate(c)),
                   zeros(c[0].rows))) for i in range(M.cols)]
    return {(b, i): x.H if b else x for b in (True, False)
            for i, x in enumerate(a)}


def multiply(word, op, dim):
    b = eye(dim)
    for x in word:
        b = clean(b*op[x])
    return b


def channel_words(M, C, Qp, c, words):
    """Use auxiliary contractions on ordinary normal words.

    Expand each letter as physical plus auxiliary. Move all auxiliary letters
    to the right and use determinants for the surviving contractions.
    """
    out = []
    n = c[0].rows
    env = clean(C-M.H*Qp*M)
    op = images(M, c)
    for w in words:
        img = zeros(n)
        for keep in product([0, 1], repeat=len(w)):
            phys = [x for x, flag in zip(w, keep) if flag]
            envc = [i for (b, i), flag in zip(w, keep) if not flag and b]
            enva = [i for (b, i), flag in zip(w, keep) if not flag and not b]
            if len(envc) != len(enva):
                continue
            sign = (-1)**sum(sum(keep[j+1:]) for j, k in enumerate(keep) if not k)
            factor = det(env.extract(enva[::-1], envc))
            img += sign*factor*multiply(phys, op, n)
        out.append(clean(img))
    return out

def stacked(mats):
    return Matrix.hstack(*(x.reshape(x.rows*x.cols, 1) for x in mats))


def check_channel():
    c = car(3)
    b = car(2)
    Qp = diag(1, 0, 0)
    words = [letters(i, j) for i in modes(2) for j in modes(2)]
    ops = images(eye(2), b)
    basis = [multiply(w, ops, 4) for w in words]
    change = stacked(basis).inv()

    def test(C, M):
        def table(T):
            return stacked(channel_words(T, C, Qp, c, words))

        A = table(M)
        T = A*change

        def phi(x):
            return (T*x.reshape(16, 1)).reshape(8, 8)

        assert phi(eye(4)) == eye(8)
        # The Qp-law is the vector with occupied first physical mode.
        for (i, j), w, B in zip(product(modes(2), repeat=2), words, basis):
            x = det(C.extract(j, i)) if len(i) == len(j) else 0
            assert phi(B)[1, 1] == x
            assert phi(B.H) == phi(B).H
        for P, occupied in [(Qp, True), (eye(3)-Qp, False)]:
            L = P*Matrix([[1, 1+I], [1-I, 2], [2*I, -1]])/7
            d = images(L, c)
            exact = slope(lambda t: table(M+t*L), Q(1, 8))
            for k, (w, B) in enumerate(zip(words, basis)):
                p = len(w) % 2
                ans = zeros(8)
                for i in range(2):
                    dc = phi(deriv(b[i], B, p))
                    da = phi(deriv(b[i].H, B, p))
                    sign = (-1)**(p+1)
                    if occupied:
                        ans += d[False, i]*da+sign*dc*d[True, i]
                    else:
                        ans += d[True, i]*dc+sign*da*d[False, i]
                assert clean(ans) == exact[:, k].reshape(8, 8)
        return T

    M = Matrix([[1, 2*I], [1+I, 1], [-1, 2-I]])/8
    C = Matrix([[4, I], [-I, 4]])/8
    for E in [C-M.H*Qp*M, eye(2)-C-M.H*(eye(3)-Qp)*M]:
        assert E[0, 0].expand() > 0 and det(E) > 0
    T = test(C, M)
    # Trace over this channel against a non-diagonal physical law.
    G = Matrix([[6, 2*I, 1], [-2*I, 5, 1+I], [1, 1-I, 4]])/12
    gamma = law(clean(C+M.H*(G-Qp)*M))
    rho = law(G)
    assert clean(rho.T.reshape(1, 64)*T) == gamma.T.reshape(1, 16)
    # Polynomial extension at a boundary covariance and zero defects.
    test(diag(1, 0), eye(3)[:, :2])
    print("Passed 64 graded channel derivatives in the interior and at the boundary,")
    print("32 reference moments and one independent induced density.")


def check_laguerre():
    # Coefficients after removing (-1)^j/(j!)^2; compare against
    # the direct exponential-times-polynomial expansion for each shell.
    count = 0
    for n in range(1, 41):
        for i in range(n):
            coeff = []
            for j in range(13):
                a = prod(F(max(0, i-k), n) for k in range(j))
                b = F(i, n)**j
                assert 0 <= b-a <= F(j*(j-1), 2*n)
                coeff.append(a)
                val = sum(coeff[k]*F(factorial(j)**2,
                          factorial(k)**2*factorial(j-k)*(2*n)**(j-k))
                          for k in range(j+1))
                assert a <= val <= a+(1+F(j, 2*n))**j-1
                count += 1
    print("Passed", count, "Laguerre coefficients and finite errors.")


def check_powers():
    beta, omega, high = F(3, 4), F(2, 3), F(13, 15)
    assert 1-beta/3 == beta
    assert 1-omega/3 == F(7, 9) > beta
    assert 1-omega/6 == F(8, 9) > high > beta > omega
    assert omega*(1+F(1, 8)) == beta and omega*F(3, 2) == 1
    for j in range(301):
        t = F(j, 400)  # t here is the exponent of Z^(-1).
        comm = max(F(0), (omega-t)/2)
        assert 1-(t+comm)/3 >= beta
        assert comm+t/2 >= omega/2
    print("Passed the two limiting exponents and 301 intermediate scales.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_state()
    check_channel()
    check_laguerre()
    check_powers()
