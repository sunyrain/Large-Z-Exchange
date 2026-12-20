"""Finite models and power counts for Nuclear-Threshold.tex.

These checks are independent of spectral and thermodynamic limits.
Run with Python 3.12 and SymPy, with assertions enabled.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from sympy import I, Matrix, Rational as Q, diag, diff, eye, simplify, sqrt, symbols


def subsets(n):
    return [s for k in range(n+1) for s in combinations(range(n), k)]


def determinant(m):
    return m.det(method="berkowitz").expand()


def exterior(u, basis):
    """All degrees of a one-particle change of basis."""
    return Matrix([[determinant(u.extract(a, b)) if len(a) == len(b) else 0
                    for b in basis] for a in basis])


def probabilities(q, basis):
    return [prod(x if i in a else 1-x for i, x in enumerate(q)) for a in basis]


def reflection(n, j):
    v = Matrix([i+1 + (i+j) % 3 * I for i in range(n)])
    u = eye(n)-2*v*v.H/(v.H*v)[0]
    u = u.applyfunc(simplify)
    assert (u.H*u).expand() == eye(n)
    return u


def wick():
    """Weighted dual norm via full Fock matrices vs one-body determinant."""
    p = [Q(9, 25), Q(16, 25), Q(25, 169), Q(144, 169)]
    total = offdiag = cases = 0
    for n in range(1, 5):
        basis = subsets(n)
        p0 = p[:n]
        ref = probabilities(p0, basis)
        cov = diag(*p0)
        # A is the square of the two-sided weight. Use similarity in det.
        a = diag(*[1/sqrt(x*(1-x)) for x in p0])
        for j in range(3):
            u = reflection(n, j)
            v = exterior(u, basis)
            assert (v.H*v).expand() == eye(2**n)
            for q in (p0, p[-n:], [Q(i+1, n+2) for i in range(n)],
                      [i % 2 for i in range(n)], [1-i % 2 for i in range(n)]):
                r = (v*diag(*probabilities(q, basis))*v.H).expand()
                assert r.trace() == 1 and r.H == r
                k = (u*diag(*q)*u.H).expand()
                if cov*k != k*cov:
                    offdiag += 1
                delta = r-diag(*ref)
                # Test all entries, including zero, in the occupation basis.
                tr = sum(delta[i, j1]*delta[j1, i]/sqrt(ref[i]*ref[j1])
                         for i in range(2**n) for j1 in range(2**n))
                det = determinant(eye(n)+(a*(k-cov))**2)
                assert (tr+1-det).expand() == 0
                total += 4**n
                cases += 1
    assert offdiag >= 30
    print(f"Full Fock weighted identity: {cases} cases, {offdiag} noncommuting, "
          f"{total} paired entries.")


def rotation():
    """Mix one occupied and one empty high channel with two low channels."""
    p = diag(1, 1, 0, 0)
    pl = eye(4)-p
    qm = diag(1, 0, 0, 0)
    qp = p-qm
    q0 = diag(1, 0, 0, 1)
    for m in range(20, 60):
        c, s = Q(m*m-1, m*m+1), Q(2*m, m*m+1)
        u = Matrix([[c, 0, -s, 0], [0, c, 0, -s],
                    [s, 0, c, 0], [0, s, 0, c]])
        q = u*q0*u.T
        k = q*qm+(eye(4)-q)*qp
        x = k-p
        assert x == (q-q0)*(qm-qp)
        assert k.T*k == p-x.T*x == c*c*p
        w = k/c
        pp = w*w.T
        assert (eye(4)-pp)*pl/c+w == u
        assert u.T*u == eye(4)
        rotated = u.T*q*u
        assert rotated == q0
        assert pl*(rotated-q)*pl == s**2*diag(0, 0, -1, 1)
    print("Polar extension and second-order low block: 40 rotations.")


def radial():
    r, b, e, v, dv, u, z = symbols("r b E v dv u z", positive=True)
    k = 2*e+2/r-2*v-b/r**2
    flux = r*(z*z+k*u*u)-u*z
    derivative = diff(flux, r)+diff(flux, u)*z-diff(flux, z)*k*u+diff(flux, v)*dv
    assert simplify(derivative-u**2*(4*e+2/r-4*v-2*r*dv)) == 0
    x = symbols("x", real=True)
    ladder = Matrix([[1-x*x, x], [(-2+x*x)*x, 1-x*x]])
    metric = diag(2-x*x, 1)
    assert determinant(ladder) == 1
    assert (ladder.T*metric*ladder).expand() == metric
    # Check the forced Liouville equation with a variable radial potential.
    a0, a1, a2, g = symbols("y dy ddy g")
    xi = sqrt(8*r)
    dx = diff(xi, r)
    f = r**Q(1, 4)*a0
    df = diff(f, r)+diff(f, a0)*a1*dx
    ddf = diff(df, r)+(diff(df, a0)*a1+diff(df, a1)*a2)*dx
    ode = -ddf/2+(b/(2*r*r)-1/r+v)*f-g
    target = a2+(1-(4*b+Q(3, 4))/xi**2-r*v)*a0+r**Q(3, 4)*g
    assert simplify(ode*r**Q(3, 4)+target) == 0
    print("Screened boundary derivative, ladder and forced radial change checked.")


def scales():
    # Exponents of Z. The TF approximation includes one additional logarithm.
    w, aa, b, R, cut = -F(2, 3), -F(17, 20), -F(3, 4), F(1, 3), F(2, 5)
    assert w/4+3*cut/4 == F(1, 3)-cut/2 == F(2, 15)
    assert w/4+3*cut/4-1 < aa
    assert w-F(4, 21) == aa-F(1, 140)
    assert aa+5*R/2 == -F(1, 60)
    assert w-2*aa/3 == -F(1, 10)
    assert -1-b/3 == b
    assert w+2*R == 0 and b+2*R == -F(1, 12)
    assert w+15*R/8 == -F(1, 24)
    assert 2*(w+3*R/2)+R/2 == -F(1, 6)
    # Envelope of the per-annulus errors as powers of s,h.
    for i in range(65):
        t = F(i, 32)  # s=h^t between h^2 and one
        d = F(1, 2)+3*t/4
        a = 1-3*t/2
        assert min(2-2*t, 2-2*d, 2*d-3*t) == a
        assert 3*t+min(2*(d-t)-5*t/2, a-3*t/2, 5*a/2) == 1
    print("Field switch, TF costs, two scale margins and high tail checked.")


def poisson_binomial(prob):
    a = [F(1)]
    for p in prob:
        a = [(1-p)*x+p*y for x, y in zip(a+[0], [0]+a)]
    return a


def tests():
    count = 0
    for m in range(1, 9):
        n = m*m
        for j, k in product(range(1, 5), repeat=2):
            q = [F((i+j) % 5, 6) for i in range(n)]
            p = [x+(1-x)*F(k, 4) for x in q]
            mean = (sum(p)+sum(q))/2
            delta = sum(p)-sum(q)
            if delta > 4*m:
                continue
            ramp = [max(0, min(1, F(1, 2)+(i-mean)/(16*m))) for i in range(n+1)]
            up, lo = map(poisson_binomial, [p, q])
            assert sum(up) == sum(lo) == 1
            signal = sum((a-b)*x for a, b, x in zip(up, lo, ramp))
            assert signal >= 3*delta/(64*m)
            assert 2*signal <= sum(abs(a-b) for a, b in zip(up, lo))
            count += 1
    print(f"Clipped count test: {count} exact product laws through 64 modes.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    scales()
    radial()
    rotation()
    tests()
    wick()
