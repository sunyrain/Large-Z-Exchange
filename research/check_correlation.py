"""Finite checks for Correlation-Exchange.tex using exact rational arithmetic.

No local spectral estimates, infinite dimensional bounds or atomic energy
asymptotics are inferred from the finite examples.
"""
from fractions import Fraction

from sympy import I, Matrix, Rational, diag, eye, im, re, simplify, symbols, zeros

from check_blocks import lift, pairs, require, states


def reflection(v):
    """Rational unitary reflection, including complex directions."""
    v = Matrix(v)
    return (eye(len(v))-2*v*v.H/(v.H*v)[0]).expand()


def comm(A, B):
    return A*B-B*A


def real_form(A, B):
    """Real representation of A+iB, preserving products and adjoints."""
    return A.row_join(-B).col_join(B.row_join(A))


def as_real(M):
    return real_form(M.applyfunc(re), M.applyfunc(im))


def wedge(M):
    return real_form(lift(M[:6, :6]), lift(M[6:, :6]))


def tr(M):
    """Real part of the original trace."""
    size = M.rows//2
    return M[:size, :size].trace()


def check_case(seed):
    """Exercise both signs of the noncommuting trace and covariance identity."""
    U = as_real(reflection([2+seed, 1, 2, 1, I, 2]))
    V = reflection([1, 3, 1, seed, 2, 1])
    Q = U*as_real(diag(1, 1, 0, 0, 0, 0))*U.T
    J = eye(12)-Q
    G = as_real(diag(*[Rational(n, 42) for n in [25, 25, 16, 16, 1, 1]]))
    R = G-Q
    S = Q*(eye(12)-G)*Q + J*G*J
    require(comm(G, Q) != zeros(12), "noncommuting reference")
    require(S == R**2+G*(eye(12)-G), "reference defect")
    u = [Rational((3*seed + j*j+seed*j) % 7, 7) for j in range(6)]
    factors = [(-1)**j*Rational(j+1, 6) for j in range(6)]
    F = as_real(V*diag(*u)*V.T)
    W = as_real(V*diag(*[x*y for x, y in zip(u, factors)])*V.T)
    require(comm(F, W) == zeros(12), "simultaneous position multipliers")
    a = Q*F*Q
    b = J*F*Q
    c = J*F*J
    A, B = wedge(b), wedge(a+c)
    mu = tr(F*G)
    m = tr(F*(G+Q))
    d = tr(F*S)
    size = len(pairs)
    M = wedge(F)-mu*eye(2*size)
    B0 = B-mu*eye(2*size)
    t1 = tr((eye(12)-G)*a*a)
    t2 = tr(G*c*c)
    xx = tr(R*F*R*F)
    V0 = tr(G*F*(eye(12)-G)*F)
    require(0 <= xx and t1 <= m*d and t1+t2 <= d, "block caps")
    X = U*as_real(diag(1, 0, 0, 0, 0, 0))*U.T
    Y = U*as_real(diag(0, 0, 1, 1, 0, 0))*U.T
    part = tr(F*X)*tr(F*Y*G*Y)
    hole = tr(F*Y)*tr(F*X*(eye(12)-G)*X)
    Y2 = eye(12)-Q-Y
    reverse = Y*W*Y2
    found = 0
    for state in states():
        def expect(op):
            return (state*op[:size, :size]).trace()

        def sq(op):
            return expect(op.T*op)

        def deficit(f):
            return tr(G*f*(eye(12)-G)*f)-sq(wedge(f)-tr(G*f)*eye(2*size))

        vr, r2 = sq(M), sq(A.T)
        omega = expect(comm(A.T, A))
        cross = 2*expect(comm(B, A))
        require(V0-omega-cross == t1+t2-xx, "reference block identity")
        require(sq(A) == omega+r2 and r2 <= m*d and omega <= m,
                "particle-hole norm and commutator")
        require(V0-vr == t1+t2-xx+r2-2*expect(A*M)-sq(A.T+B0),
                "variance identity with the last square retained")
        require(sq(B0) >= t2-2*m*d, "charge cancellation")
        require(max(0, V0-vr-d)**2 <= 9*r2*V0, "large cap")
        require(max(0, V0-vr-7*m*d)**2 <= 36*r2*m, "small cap")
        require(sq(wedge(X*W*Y)) <= min(part, hole), "two orientations")
        require(sq(wedge(reverse.T)) <= sq(wedge(reverse))+
                tr(G*reverse*reverse.T), "same-sign swap")
        require(sq(wedge(Y*W*Y)) <= 2*tr(G*Y*W*Y*W*Y), "total particle bound")
        alpha = Rational(1, 5+seed)
        dp, dn = deficit(F+alpha*W), deficit(F-alpha*W)
        MW = wedge(W)-tr(G*W)*eye(2*size)
        mixed = tr(G*F*(eye(12)-G)*W)-expect(M*MW)
        require(dp-dn == 4*alpha*mixed, "polarization")
        require(2*alpha*abs(mixed) <= max(0, dp)+max(0, dn)+abs(deficit(F))+
                alpha**2*sq(MW), "polarized bound")
        found += int(cross != 0 and (state*(A*M)[size:, :size]).trace() != 0)
    return found


def filled_copy(seed):
    """One particle and an independent filled rank-one reference, in six modes."""
    v = Matrix([1, seed, 1])
    w = Matrix([2, 1, seed+2])
    G = v*v.T/v.dot(v)
    Q = w*w.T/w.dot(w)
    J = eye(3)-Q
    c = diag(1, Rational(3, 5), 0)
    d = diag(0, Rational(4, 5), 1)
    U = c.col_join(d)
    require(U.T*U == eye(3), "copy isometry")
    out = U.T*diag(G, Q)*U
    S = J*out*J+Q*(eye(3)-out)*Q

    def localized(A, k):
        return J*k*A*k*J+Q*k*(eye(3)-A)*k*Q

    require(S == localized(G, c)+localized(Q, d), "filled complementary defect")
    chi = c*(G-Q)
    proj = c*G-Q*c
    require(proj*proj.T == localized(G, c)-c*G*(eye(3)-G)*c, "localized row")
    require((2*(localized(G, c)+localized(Q, c))-chi*chi.T).is_positive_semidefinite,
            "localized square inequality")
    f = v.col_join(zeros(3, 1))
    g = zeros(3, 1).col_join(w)
    state = Matrix([f[i]*g[j]-f[j]*g[i] for i, j in pairs])
    state = state*state.T/state.dot(state)
    F = diag(Rational(1+seed, 9), 0, 0)
    A = lift(U*F*U.T)
    require(A == lift(diag(F, zeros(3))), "observable unchanged on the plateau")
    for j in range(1, 5):
        require((state*(A**j)).trace() == (G*F**j).trace(), "local count moments")
    # A cutoff outside its plateau must not be treated as identity.
    other = diag(0, 1, 0)
    require((state*lift(U*other*U.T)).trace() == (out*other).trace(),
            "tested mixed one-body matrix")
    return (out*other).trace() != (G*other).trace()


def scales():
    h, l, t, z, e, q, a = symbols("h l t z e q a", positive=True)
    D = (l/h)**2/t**2
    m = (t/l)**3
    require(simplify(m*D**Rational(3, 2)-h**-3) == 0, "tail rank balance")
    require(simplify(t**3*e/(h**3*D)-t**5*l**-4*(l/h)*(l*e)) == 0,
            "tail energy balance")
    require(simplify((q/(q*q+a*a*q**4))**2+(a*q*q/(q*q+a*a*q**4))**2
                     -1/(q*q+a*a*q**4)) == 0, "Fourier decomposition")
    # Check the two integrable powers and the logarithmic borderline.
    from sympy import integrate, log
    for power, cost, factor in ((6, -5, Rational(1, 2)),
                                (Rational(9, 2), -Rational(7, 2), 2)):
        value = integrate(t**(power-5)*l**cost, (t, 0, l))
        require(simplify(value-factor*l**-3) == 0, "small balls")
    require(simplify(integrate(t**(-1), (t, l, 1))+log(l)) == 0, "single logarithm")
    # B is the annulus radius in TF units. Exponents below use B=h^(-x).
    x_max = Fraction(2, 5)+Fraction(1, 1000)
    require(1-2*x_max > 0, "localized extra kinetic allowance")
    require(1-x_max > Fraction(1, 2), "outer smoothing larger than wavelength")
    require(Fraction(1, 12)-Fraction(3, 200) > 0, "cutoff iteration")
    require(200*Fraction(1, 100) > 3-Fraction(7, 6), "iteration terminates")
    require(Fraction(7, 5)-Fraction(1, 6) < Fraction(4, 3), "exterior smoothing")
    require(Fraction(7, 6)+2 < 4, "large smooth cutoff")
    # The two-copy high-energy loss cancels before the final summation.
    for B, L, M in ((z, h/z**Rational(1, 2), 1), (1/z, h/z, 1/z)):
        cost = (h*B)**-1*(L/M)*L**-4*(L/h)
        require(simplify(cost-h**-4*M**-4) == 0, "weighted high energy sum")


def main():
    n = 6
    active = sum(check_case(seed) for seed in range(1, n+1))
    require(active > 0, "complex off-diagonal term exercised")
    copies = sum(filled_copy(seed) for seed in range(1, n+1))
    require(copies >= 4, "off-plateau defect exercised")
    scales()
    print(f"PASS  {3*n} complex reference and variance checks, {active} with active cross terms")
    print(f"PASS  {n} filled complementary copies, {4*n} local moment identities")
    print("PASS  high-energy balance, Fourier multiplier, ball integrals and exponent checks")


if __name__ == "__main__":
    main()
