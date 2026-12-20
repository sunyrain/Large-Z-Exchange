"""Finite checks of the physical commutator and the optimal-radius law.

All matrices and scale tests use exact arithmetic. The many-body and
semiclassical estimates in the research draft still require analytic review.
"""
from fractions import Fraction as Q

from sympy import I, Matrix, Rational, diag, eye, zeros

from check_blocks import lift, pairs, require, states


def commutator(A, B):
    return A*B-B*A


def annihilator(u):
    """Map wedge^2 R^6 to R^6 by annihilating u."""
    D = zeros(6, len(pairs))
    for j, (a, b) in enumerate(pairs):
        D[b, j] = u[a]
        D[a, j] = -u[b]
    return D


def field_test(seed):
    """Compare the two-body commutator to the two orderings of one Fourier pair."""
    T = Matrix(6, 6, lambda a, b: (1+a+seed*b+seed*a*b) % 7-2)
    modes = [I**((seed*j+j*j) % 4) for j in range(6)]
    m = diag(*modes)
    tau = Matrix([Rational(1+j, 10) for j in range(6)])
    J = Matrix(6, 6, lambda i, j: (modes[i]*modes[j].conjugate() +
                                    modes[j]*modes[i].conjugate())/2)
    bg = J*tau
    W = diag(*(J[i, j]-bg[i]-bg[j] for i, j in pairs))
    predicted = zeros(len(pairs))
    subtraction = zeros(len(pairs))
    for M in (m, m.H):
        D = commutator(M, T)
        residual = lift(M.H)-(M.H*diag(*tau)).trace()*eye(len(pairs))
        predicted += residual*lift(D)/2
        subtraction += lift(M.H*D)/2
    require((predicted-subtraction-commutator(W, lift(T))).expand() == zeros(len(pairs)), "physical commutator")
    require(subtraction != zeros(len(pairs)), "self subtraction is active")

    G = diag(*[Rational(a, 42) for a in (25, 25, 16, 16, 1, 1)])
    L = Matrix(6, 6, lambda a, b: (2*a+3*b+seed) % 5-1)
    particles = lift(T*L)
    holes = lift(L*T)-(L*T).trace()*eye(len(pairs))
    for state in states():
        require((particles.T*particles*state).trace() <=
                (T.T*T).trace()*(L*G*L.T).trace(), "particle orientation")
        require((holes.T*holes*state).trace() <=
                (T.T*T).trace()*(L.T*(eye(6)-G)*L).trace(), "hole orientation")

    f = diag(*[j-seed for j in range(6)])
    c = Rational(seed, 7)
    for u in T.columnspace():
        D = annihilator(u)
        require((f-c*eye(6))*D == D*(lift(f)-c*eye(len(pairs)))-annihilator(f*u),
                "pull a field through the annihilator")
    return T.rank()


def slater_test(seed):
    """Compare the commutator at a filled Slater state to direct minus exchange."""
    u = Matrix([1+((seed+1)*j+3) % 11 for j in range(6)])
    v = Matrix([2+((seed+2)*j+j*j) % 13 for j in range(6)])
    U = (eye(6)-2*u*u.T/u.dot(u))*(eye(6)-2*v*v.T/v.dot(v))
    a, b = U[:, 0], U[:, 1]
    state = Matrix([a[i]*b[j]-a[j]*b[i] for i, j in pairs])
    require(state.dot(state) == 1, "filled state")
    G = a*a.T+b*b.T
    T = Matrix(6, 6, lambda i, j: (seed+i*j+i+2*j) % 7-2)
    J = Matrix(6, 6, lambda i, j: Rational(1+(i+j) % 3, 1+abs(i-j)))
    W = diag(*(J[i, j] for i, j in pairs))
    bg = J*Matrix(G.diagonal()).T
    hf = diag(*bg)-J.multiply_elementwise(G)
    exact = (state.T*commutator(W, lift(T))*state)[0]
    expected = (commutator(hf, T)*G).trace()
    require(exact == expected, "filled field commutator")
    # Expand the unweighted four-annihilator contraction in position space.
    def kill2(x, z):
        return (z.T*annihilator(x)*state)[0]
    A = eye(6)
    e = [A[:, j] for j in range(6)]
    rows = [[kill2(T.T*x, z) for z in e] for x in e]
    for i, x in enumerate(e):
        for j, z in enumerate(e):
            require(rows[i][j] == kill2(G*T.T*x, G*z), "filled negative columns")
    p = sum(J[i, j]*rows[i][j]*kill2(e[i], e[j])
            for i in range(6) for j in range(6))
    require(p == (T.T*hf*G).trace(), "ordered contraction")
    return exact != 0


def test_division():
    """Two spectral orientations and the spatial moment of divided tests."""
    A = Matrix(6, 6, lambda i, j: (-1)**(i+j)*Rational((i+2)*(j+3), 3+i+j))
    spatial = Matrix(6, 6, lambda i, j: Rational(i-j, 2+i+j))
    count = 0
    for scale in (Q(1, 128), Q(1, 4), Q(1), Q(128)):
        p = [Rational(scale.numerator, scale.denominator)*x
             for x in (-11, -5, -1, 1, 3, 10)]
        P = diag(*p)
        for mask in ((0, 1), (1, 2, 3), (2, 3), (3, 5)):
            rows = [int(i in mask) for i in range(6)]
            l = diag(*rows)
            r = eye(6)-l
            T = Matrix(6, 6, lambda i, j: l[i, i]*A[i, j]*r[j, j]/(p[i]-p[j])
                       if i != j else 0)
            require(commutator(P, T) == l*A*r, "spectral division")
            require(commutator(spatial, l*A*r) ==
                    commutator(commutator(spatial, P), T) +
                    commutator(P, commutator(spatial, T)), "spatial moment")
            U = Matrix(6, 6, lambda i, j: Rational(i*j+2, i+j+1))
            require((l*A*r*U).trace() == -(T*commutator(P, U)).trace(), "pairing")
            count += 1
    print(f"Spectral division: {count} exact commutator, moment and pairing checks")


def test_profile():
    from sympy import diff, log, pi, simplify, symbols
    r, a = symbols("r a", positive=True)
    c = Rational(7, 24)/pi**2
    f = c*log(r)-2*(r/a)**Rational(3, 2)/(27*pi**2)
    t = a*Rational(21, 8)**Rational(2, 3)
    require(simplify(diff(f, r).subs(r, t)) == 0, "optimal radius")
    require(simplify(diff(f, r, r).subs(r, t)+3*c/(2*t*t)) == 0, "curvature")
    require(simplify(f.subs(r, t)-c*(log(t)-Rational(2, 3))) == 0, "finite maximum")
    print("Radial profile: stationary point, curvature and finite maximum")


def test_scales():
    # All exponents are powers of the local parameter lambda.
    sig = Q(1, 18)
    a = b = sig/8
    require(sig-2*a-3*b/2 == 9*sig/16, "intermediate window")
    eps = sig/10000
    beta = eps/20
    eta = eps*8
    require(eps/2-3*beta/4 >= eps/3, "long-field projection")
    require(eta/2-2*eps == 2*eps, "far frozen commutator")
    require(1-7*eta/2-2*eps > 2*eps, "near frozen commutator")
    require(1-5*eta >= eta, "frozen projection tail")
    require(Q(1, 4)-2*eps > 2*eps, "four annihilators")
    require(Q(3, 20)*sig-2*eps >= 2*eps, "outer normalization")
    count = 0
    # t0=lambda/d, band radius r. Test the endpoints and the intersection
    # vertex in the long and intermediate regions of the scale diagram.
    for b in [Q(0), eps, 1-eps, 1-sig/100]:
        for c in {Q(0), 1-eps, min(1-eps, 1-b)}:
            exponent = c + (b+min(b, 1-c))/2 + max(Q(0), 1-b-c)
            require(exponent >= 1, "first moment vs. field width")
            count += 1
    print(f"Scales: {count} band intersections and positive endpoint margins")


if __name__ == "__main__":
    n = sum(field_test(i) for i in range(8))
    active = sum(slater_test(i) for i in range(8))
    require(active > 0, "nontrivial filled contractions")
    print(f"Physical field: 8 exact commutators, {n} annihilator identities, 48 particle/hole bounds")
    print(f"Slater field: 8 exact comparisons ({active} nonzero), 288 projected pairs")
    test_division()
    test_profile()
    test_scales()
