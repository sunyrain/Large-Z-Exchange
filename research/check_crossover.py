"""Independent finite checks for Nuclear-Crossover.tex.

mpmath (a dependency of SymPy) evaluates regular radial waves, small
fermionic matrices, and one-variable integrals. This is a numerical and
algebraic regression test, not an interval proof of a continuum limit.
"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache

import mpmath as mp
from sympy import Matrix, diff, simplify, symbols

if not __debug__:
    raise RuntimeError("Run without -O")

mp.mp.dps = 48


def geometry():
    u, h, k, a, b, x, y = symbols("u h k a b x y", positive=True)
    d, p2 = 1/u-u, 2-u*u+2*h*k
    step = Matrix([[d, 1], [-p2, d]])
    assert simplify(step.det()-(u**(-2)+2*h*k)) == 0
    T = (1+u*u)*(2-u*u)**F(1, 2)/3
    assert simplify(diff(T, u)-u*(1-u*u)/(2-u*u)**F(1, 2)) == 0
    assert simplify(a*a/(a*a+b*b)+b*b/(a*a+b*b)-1) == 0
    assert simplify(4*u/((1+u)**2*(u**2-1))
                    -1/(u**2-1)+1/(u+1)**2-2/(u+1)**3) == 0
    assert simplify((1-(1-2*x)*(1-2*y))/2 - ((1-x)*y+(1-y)*x)) == 0
    assert F(4+6-4, 18) == F(1, 3)
    print("PASS radial step determinant, angle, both denominators, angular mass")


@lru_cache(None)
def radial_seed(M, energy):
    # M=sqrt(R), scaled energy is energy.  Solve via a Kummer function,
    # independently of the phase expansion in the paper.
    R = mp.mpf(M)**2
    if not energy:
        val = R*mp.hyp0f1(2, -2*R)
        deriv = mp.hyp0f1(1, -2*R)
    else:
        k = mp.sqrt(-2*mp.mpf(energy)/M**3)
        a = 1-1/k
        f = mp.hyp1f1(a, 2, 2*k*R)
        df = a*k*mp.hyp1f1(a+1, 3, 2*k*R)
        val = R*mp.exp(-k*R)*f
        deriv = mp.exp(-k*R)*((1-k*R)*f+R*df)
        assert max(abs(mp.im(val)), abs(mp.im(deriv))) < mp.mpf("1e-36")
    return mp.re(val)/mp.sqrt(M), mp.re(deriv)*mp.sqrt(M)


@lru_cache(None)
def angular(M, l, energy):
    f, df = radial_seed(M, energy)
    for j in range(1, l+1):
        u = mp.mpf(j)/M
        d = 1/u-u
        p2 = 2-u*u+2*energy/M
        den = mp.sqrt(d*d+p2)
        f, df = (d*f+df)/den, (d*df-p2*f)/den
    return f, df


def radial():
    count, errors = 0, []
    for M in (16, 64, 256):
        err = 0
        for ratio in ("0", ".25", ".75", "1", "1.25"):
            l = int(mp.mpf(ratio)*M)
            z = mp.mpf(l)/M
            T = (1+z*z)*mp.sqrt(2-z*z)/3
            for left, right in [("-2", "1"), ("0", "-1"), ("-.1", ".1"),
                                ("-.0000001", ".0000001")]:
                a, b = mp.mpf(left), mp.mpf(right)
                x, y = angular(M, l, a)
                v, w = angular(M, l, b)
                observed = (x*w-v*y)/(2*(a-b))
                expected = T*mp.sinc(T*(a-b))/(4*mp.pi)
                err = max(err, abs(observed-expected))
                count += 1
        errors.append(err)
    print(f"Radial overlap max errors for M=16,64,256: {', '.join(mp.nstr(e,7) for e in errors)}")
    assert max(errors) < mp.mpf(".025") and errors[-1] < mp.mpf(".002")
    print(f"PASS {count} radial overlaps, including near-coincident energies")


def regular_direct(M, l, energy):
    r = mp.mpf(M)**2
    E = energy/M**3
    c = mp.fprod(-mp.sqrt(2*E+mp.mpf(j)**-2)/(2*j+1)
                 for j in range(1, l+1))
    if E:
        k = mp.sqrt(-2*E)
        a = l+1-1/k
        b = 2*l+2
        f = mp.hyp1f1(a, b, 2*k*r)*mp.exp(-k*r)
        df = 2*k*a/b*mp.hyp1f1(a+1, b+1, 2*k*r)*mp.exp(-k*r)-k*f
    else:
        f = mp.hyp0f1(2*l+2, -2*r)
        df = -mp.hyp0f1(2*l+3, -2*r)/(l+1)
    return c*r**(l+1)*f/mp.sqrt(M), c*r**l*((l+1)*f+r*df)*mp.sqrt(M)


def channel_checks():
    n = 0
    for M in (16, 64):
        for l in (1, M//4, M//2, M, 5*M//4):
            for energy in map(mp.mpf, ("-2", "-.5", "0", "1")):
                f = angular(M, l, energy)
                g = regular_direct(M, l, energy)
                assert max(abs(x-y) for x, y in zip(f, g)) < mp.mpf("1e-35")
                n += 1
    print(f"PASS {n} separate Kummer solutions at the outer boundary")


def mp_power(A, p):
    values, basis = mp.eigh(A)
    assert min(values) > 0
    return basis*mp.diag([z**p for z in values])*basis.H


def tr(A):
    return sum(A[j, j] for j in range(A.rows))


def fock(C):
    # Direct exterior powers, with an explicit basis ordered by particle count.
    M = C.rows
    T = C*(mp.eye(M)-C)**-1
    sets = [a for k in range(M+1) for a in combinations(range(M), k)]
    X = mp.zeros(2**M)
    for i, a in enumerate(sets):
        for j, b in enumerate(sets):
            if len(a) == len(b):
                X[i, j] = mp.det(mp.matrix([[T[u, v] for v in b] for u in a])) if a else 1
    return X*mp.det(mp.eye(M)-C)


def coeff(x, y, t):
    u, v = (1-x)*y, x*(1-y)
    if x == y:
        return t*(1-t)/u
    return (u**t-v**t)*(u**(1-t)-v**(1-t))/(u-v)**2


def affinity(P, Q, t):
    I = mp.eye(P.rows)
    return mp.det(mp_power(I-P, t)*mp_power(I-Q, 1-t)+mp_power(P, t)*mp_power(Q, 1-t))


def cycle(P, Q):
    E = mp.eye(P.rows)
    R = mp_power(P*(E-P)**-1, mp.mpf(".25"))
    S = mp_power(Q*(E-Q)**-1, mp.mpf(".25"))
    return mp.sqrt(mp.det(E-P)*mp.det(E-Q))*mp.det(E+R*S*R*S)


def compare():
    cases = 0
    for occupations in [(".15", ".51", ".88"), (".83", ".83", ".24"),
                        (".327", ".19", ".69"), (".5", ".5", ".5")]:
        p = list(map(mp.mpf, occupations))
        P = mp.diag(p)
        v = mp.matrix([1, -mp.j, mp.mpc(".5", ".75")])
        v = v/mp.norm(v)
        H = v*v.H
        Q = P-mp.mpf(".03125")*H
        A, B = fock(P), fock(Q)
        assert abs(tr(A)-1)+abs(tr(B)-1) < mp.mpf("1e-39")
        delta = mp.fsum(abs(x) for x in mp.eigh(A-B, eigvals_only=True))
        U, V = mp_power(A, mp.mpf(".5")), mp_power(B, mp.mpf(".5"))
        fidelity = tr(mp_power(U*B*U, mp.mpf(".5")))
        assert mp.re(tr(U*V)) <= mp.re(fidelity)+mp.mpf("1e-39")
        assert 2-delta <= 2*mp.re(tr(U*V))
        pa, ea = mp.eigh(A)
        pb, eb = mp.eigh(B)
        common = sum(min(pa[i], pb[j])*abs((ea.H*eb)[i, j])**2
                     for i in range(len(pa)) for j in range(len(pb)))
        assert common <= 2-delta
        harmonic = 2*sum(pa[i]*pb[j]/(pa[i]+pb[j])*abs((ea.H*eb)[i, j])**2
                         for i in range(len(pa)) for j in range(len(pb)))
        X = mp_power(A, mp.mpf(".25"))*mp_power(B, mp.mpf(".25"))
        assert abs(tr(X*X)-cycle(P, Q)) < mp.mpf("1e-36")
        assert 0 <= 2-delta-harmonic <= mp.re(tr(X*X))
        eps = mp.mpf("1e-10")
        d = sum(mp.log(cycle(P, P+u*eps*H)) for u in (1, -1))/eps**2
        expected = -sum(abs(H[i, j])**2*(4*coeff(p[i], p[j], mp.mpf(".25"))
                        -2*coeff(p[i], p[j], mp.mpf(".5")))
                        for i in range(3) for j in range(3))
        assert abs(d-expected) < mp.mpf("1e-15")
        for tau in ("0", ".2", ".76", "2"):
            t = mp.mpc(".5", tau)
            first = tr(mp_power(A, t)*mp_power(B, 1-t))
            assert abs(first-affinity(P, Q, t)) < mp.mpf("1e-36")
            eps = mp.mpf("1e-10")
            d = sum(mp.log(affinity(P, P+u*eps*H, t)) for u in (1, -1))/eps**2
            expected = -sum(abs(H[i, j])**2*coeff(p[i], p[j], t)
                            for i in range(3) for j in range(3))
            assert abs(d-expected) < mp.mpf("1e-15")
            cases += 1
    print(f"PASS {cases} Fock power traces and Hessians with multiplicities")
    print("PASS four harmonic bounds, cyclic power traces and cyclic Hessians")


def rotations():
    # Exact determinants of occupied blocks, with left and right unitary probes.
    p = list(map(mp.mpf, (".13", ".45", ".81", ".81")))
    n = len(p)
    X = mp.diag(list(map(mp.sqrt, p)))
    Y = mp.diag([mp.sqrt(1-x) for x in p])
    V, W = mp.zeros(2*n, n), mp.zeros(2*n, n)
    V[:n, :], V[n:, :] = X, Y
    W[:n, :], W[n:, :] = Y, -X
    assert mp.norm(V.H*W) < mp.mpf("1e-40")
    u = mp.matrix([mp.mpf(i+1)/6 for i in range(n)])
    F1 = u*u.H
    F2 = mp.matrix(n)
    for i in range(n):
        for j in range(n):
            F2[i, j] = (i-j)*mp.j/(n*n)
    A = Y*F1*X
    Q = mp.matrix(n)
    for i, x in enumerate(p):
        for j, y in enumerate(p):
            Q[i, j] = -A[i, j]/(x+y-2*x*y)
    G = W*Q*V.H-V*Q.H*W.H
    assert mp.norm(Y*Q*X+X*Q.H*Y+F1) < mp.mpf("1e-42")
    t = mp.mpf("1e-10")
    count = 0
    for a, b in [(F1, F2), (F2, F1), (F1, F1+F2), (F2, F1-F2)]:
        left, right = mp.zeros(2*n), mp.zeros(2*n)
        left[:n, :n] = mp.j*a
        right[n:, n:] = -mp.j*b
        assert mp.norm(left*right-right*left) == 0
        assert mp.norm(W.H*left*V-mp.j*Y*a*X) < mp.mpf("1e-42")
        assert mp.norm(W.H*right*V-mp.j*X*b*Y) < mp.mpf("1e-42")
        for ops in ((left, right, G), (-G, left, right, G), (G, right, left)):
            rot = mp.eye(2*n)
            tangent, mean = [], 0
            for op in ops:
                rot = rot*mp.expm(t*op)
                tangent.append(W.H*op*V)
                mean += tr(V.H*op*V)
            observed = mp.log(mp.det(V.H*rot*V)*mp.exp(-t*mean))/t**2
            expected = -sum(tr(f.H*f) for f in tangent)/2
            expected -= sum(tr(f.H*g) for f, g in combinations(tangent, 2))
            assert abs(observed-expected) < mp.mpf("1e-8")
            count += 1
    print(f"PASS {count} centered left, right and transfer products")


def explicit(t):
    return -1-(1-2*t)*mp.pi*mp.cot(mp.pi*t)+t*(1-t)*mp.pi**2*mp.csc(mp.pi*t)**2


def comparison():
    # Integrate on the logarithmic axis, combining opposite arguments.
    # This form does not subtract nearly equal cubic singularities.
    tests = [mp.mpc(x, y) for x, y in ((".5", "0"), (".25", "0"), (".5", ".375"),
              (".12", ".7"), (".25", "1.5"), (".78", "-.65"), (".5", "3"))]
    for t in tests:
        f = lambda y: y*mp.sinh(t*y/2)*mp.sinh((1-t)*y/2)/mp.sinh(y/2)**3
        value = mp.quad(f, [0, 1, 5, 10, 30, 90, mp.inf])
        assert abs(value-explicit(t)) < mp.mpf("1e-36")
    psi = lambda u: 4*mp.re(explicit(mp.mpc(".5", u)))/mp.pi**2
    assert abs(mp.diff(psi, 0, 2)/2-(12-mp.pi**2)) < mp.mpf("1e-40")
    c2 = 4-8/mp.pi-8/mp.pi**2
    assert abs(4*(4*explicit(mp.mpf(".25"))-2*explicit(mp.mpf(".5")))/mp.pi**2-c2) < mp.mpf("1e-40")
    print("PASS seven direct exponent integrals, curvature and second exponent")
    print("s     harmonic integral      ratio to leading term")
    for n in (1, 4, 16, 64):
        s = mp.mpf(n)
        f = lambda y: 2*mp.sech(mp.pi*y/s)*mp.exp(-s**2*(psi(y/s)-psi(0)))
        value = mp.quad(f, [0, 1, 3, 7, 18, mp.inf])
        ratio = value/mp.sqrt(mp.pi/(12-mp.pi**2))
        if n > 1:
            assert abs(ratio-1) < mp.mpf(3)/s**2
        print(n, mp.nstr(value*mp.exp(-s**2*psi(0))/s, 12), mp.nstr(ratio, 12))


def integrals():
    pi = mp.pi
    cuts = [-mp.inf, -3, 0, 3, mp.inf]
    for j in range(6):
        x = lambda u: (1-mp.tanh(u))/2
        value = mp.quad(lambda u: x(u)**j*mp.sech(u)**2/2, cuts)
        assert abs(value-1/mp.mpf(j+1)) < mp.mpf("1e-40")
    root = 2*mp.quad(lambda x: mp.atanh(x)/x, [0, 1])/2
    app = 8*mp.quad(lambda v: v*mp.log(v)/((1+v)**2*(v*v-1)), [0, 1])
    assert abs(root-pi*pi/8) < mp.mpf("1e-40")
    assert abs(app-(pi*pi/4-1)) < mp.mpf("1e-40")
    print("PASS six compression moments and two overlap integrals")
    print("signal    normal bound    pure bound     root fidelity    affinity")
    for value in (".25", ".5", "1", "2", "3", "4"):
        s = mp.mpf(value)
        low = 2*mp.erf(s/mp.sqrt(2))
        high = 2*mp.sqrt(1-mp.exp(-s*s))
        f, a = mp.exp(-s*s/2), mp.exp(-(1-4/pi**2)*s*s)
        assert 0 < low < high < 2 and a < f
        print("  ".join(mp.nstr(q, 10) for q in (s, low, high, f, a)))


if __name__ == "__main__":
    geometry()
    radial()
    channel_checks()
    compare()
    rotations()
    integrals()
    comparison()
