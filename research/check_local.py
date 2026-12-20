"""Rational checks and Fourier diagnostics for Local-Exchange.tex.

These finite calculations test normalization and signs independently of the
limiting analytic argument. They do not certify the operator estimates.
"""
from fractions import Fraction as Q

from sympy import Matrix, Rational, diag, eye, zeros

from check_blocks import lift, pairs


def require(ok, context):
    if not ok:
        raise ArithmeticError(context)


def reflected(i):
    """Eight real orbitals. Orbitals 0 and 7 are full and empty."""
    u = Matrix([i+j+1 for j in range(8)])
    v = Matrix([i-(-1)**j*(j+2) for j in range(8)])
    V = (eye(8)-2*u*u.T/u.dot(u))*(eye(8)-2*v*v.T/v.dot(v))
    require(V*V.T == eye(8), "orthogonal frame")
    return V


def annihilate2(u, v, coeff):
    """Apply a(v)a(u) to a linear combination of the three determinants."""
    w = zeros(8, 1)
    for k, c in enumerate(coeff):
        # Occupied indices in increasing order 0, j, l.
        j, l = 2*k+1, 2*k+2
        w[0] += c*(u[j]*v[l]-u[l]*v[j])
        w[j] += c*(u[l]*v[0]-u[0]*v[l])
        w[l] += c*(u[0]*v[j]-u[j]*v[0])
    return w


def split_columns(V, idx, factors):
    a = V[:, idx]*diag(*factors)
    return a, a*a.T


def mixed_case(test, rank, coeff):
    """Compare the full ordered pairs to a compression on the active wedge."""
    V = reflected(test)
    vals = [Rational(1+(j+test) % 3, 3) for j in range(rank)]
    U, F = split_columns(V, list(range(rank)), vals)
    W, G = split_columns(V, list(range(rank)), list(reversed(vals)))
    B = V[:, :rank]*V[:, :rank].T
    norm = sum(c*c for c in coeff)
    p = [Rational(c*c, norm) for c in coeff for _ in range(2)]
    gamma, eta = diag(1, *p, 0), diag(*p)
    H = diag(1, 1, 1, 0, 0, 0, 0, 0)
    J = eye(8)-H
    m = (B*H).trace()
    b = (B*(H*(eye(8)-gamma)+J*gamma)).trace()
    n = (B*gamma).trace()
    require(0 <= b <= 1 and m <= 2*n, "local occupations")
    hhc = hlc = lhc = llc = cross = actual = 0
    for i in range(rank):
        for j in range(rank):
            u, v = U[:, i], W[:, j]
            hh = annihilate2(H*u, H*v, coeff)
            hl = annihilate2(H*u, J*v, coeff)
            lh = annihilate2(J*u, H*v, coeff)
            ll = annihilate2(J*u, J*v, coeff)
            # Test exterior signs against an unprojected direct evaluation.
            a = annihilate2(u, v, coeff)
            require(a == hh+hl+lh+ll, "four ordered blocks")
            hhc += hh.dot(hh)/norm
            hlc += hl.dot(hl)/norm
            lhc += lh.dot(lh)/norm
            llc += ll.dot(ll)/norm
            cross += hh.dot(ll)/norm
            actual += a.dot(a)/norm
    det = lambda P: (F*P).trace()*(G*P).trace()-(F*P*G*P).trace()
    require(0 <= hhc <= m*m and hhc >= det(H)-5*m*b, "two commuting holes")
    require(max(lhc, hlc) <= m*b, "mixed low annihilator")
    require(cross**2 <= m*m*b*(1+b), "high-high vs low-low")
    require(abs(det(gamma)-det(H)) <= 6*n*b, "trace-norm comparison")
    D = det(gamma)-actual
    # Compute the active covariance independently in dimension 15.
    vec = zeros(len(pairs), 1)
    for k, c in enumerate(coeff):
        vec[pairs.index((2*k, 2*k+1))] = c
    A, C = F[1:7, 1:7], G[1:7, 1:7]
    NA, NC = lift(A), lift(C)
    ta, tc = NA*vec-(eta*A).trace()*vec, NC*vec-(eta*C).trace()*vec
    QAC = (A*eta*C*(eye(6)-eta)).trace()
    require(D == QAC-ta.dot(tc)/norm, "active covariance with two different weights")
    require(D <= n*n and D**2 <= n**4+actual**2, "absolute cap")
    # A coarse squared version of the bound after the four estimates.
    require(max(D, 0)**2 <= 2400*n*n*(1+n)*b, "mixed two-block estimate")
    return int(bool(cross > 0)), int(bool(cross < 0)), int(bool(D < 0))


def test_mixed():
    tests = [mixed_case(i, rank, c) for i, rank in enumerate((2, 3, 4, 5, 6, 7), 1)
             for c in ((13, 2, 1), (13, -2, 1), (47, 1, -3), (31, -1, -2))]
    pos, neg, below = [sum(x) for x in zip(*tests)]
    require(min(pos, neg, below) > 0, "both interference signs")
    print(f"Mixed pairs: {len(tests)} rational tests, HH/LL signs {pos} positive, {neg} negative")
    # A coherent or dephased superposition of two disjoint k-particle
    # determinants. The second is occupied with probability 1/k². In its
    # region the number of low particles has small mean but variance of
    # order one. An absolute two-block cap would be false.
    for k in (4, 8, 16, 64, 1024):
        p = Q(1, k*k)
        mean = k*p
        pair = k*(k-1)*p
        D = mean**2-k*p*p-pair
        require(D < -Q(1, 2) and D == -k*(k-1)*p*(1-p), "rare low particles")
    print("Rare low occupations: 5 checks of the one-sided obstruction")



def test_fourier():
    """Exact discrete analogue of the vector-valued commutator on Z/4Z cubed.

    Fourier phases are fourth roots of unity, so the integer calculations
    below are exactly represented (all magnitudes are much less than 2^53).
    """
    from itertools import product
    points = list(product(range(4), repeat=3))
    N = len(points)
    def sub(p, q):
        return tuple((x-y) % 4 for x, y in zip(p, q))
    phase = {(p, q): (-1j)**(sum(x*y for x, y in zip(p, q)) % 4)
             for p in points for q in points}
    def ft(f):
        return {p: sum(phase[p, x]*f[x] for x in points) for p in points}
    w = {p: (p[0]+p[1]**2+2*p[2]) % 5-2 for p in points}
    what = ft(w)
    count = 0
    for R in range(1, 7):
        F = {x: int(sum(min(y, 4-y)**2 for y in x) <= R) for x in points}
        beta = ft(F)
        for d in range(3):
            mu = {p: (p[d]**2+3*p[(d+1) % 3]-p[(d+2) % 3]) % 7-3 for p in points}
            mhat = ft(mu)
            direct = {z: sum(mu[x]*(w[x]-w[z])*F[sub(z, x)] for x in points)
                      for z in points}
            trans = ft(direct)
            for p in points:
                mode = sum(what[k]*(beta[p]-beta[sub(p, k)])*mhat[sub(p, k)] for k in points)
                require(N*trans[p] == mode, "mixed Fourier kernel")
                count += 1
            require(N*sum(x*x for x in direct.values()) ==
                    sum((x*x.conjugate()).real for x in trans.values()), "Plancherel")
    print(f"Ball commutator: {count} discrete Fourier coefficients and 18 norm identities")


def test_spherical_symbol():
    from sympy import cos, diff, integrate, pi, simplify, sin, symbols
    q, r = symbols("q r", positive=True)
    m = 4*pi*(sin(q)-q*cos(q))/q**3
    require(simplify(4*pi*integrate(r*sin(q*r)/q, (r, 0, 1))-m) == 0,
            "radial ball integral")
    require(simplify(diff(m, q)-4*pi*sin(q)/q**2+3*m/q) == 0,
            "first ball moment")
    # For the translated two-blob test, the volume of the symmetric
    # difference of two balls of separation 2a follows by subtracting caps.
    a, t, u = symbols("a t u", positive=True)
    cap = integrate(pi*(t*t-u*u), (u, a, t))
    require(simplify(8*pi*t**3/3-4*cap-4*pi*a*(t*t-a*a/3)) == 0,
            "symmetric difference")
    tail = 4*pi**2*((sin(q)-q*cos(q))**2/q**4+sin(q)**2/q**2)
    require(simplify(diff(tail, q)+q*m*m) == 0, "truncated ball energy")
    print("Continuum symbols: ball, first moment, translated caps and truncated energy")


def test_step():
    """Exact shell sums for two constrained Slater minimizers."""
    from sympy import simplify, sqrt, symbols
    c = symbols("c", positive=True)  # c = 1/sqrt(4+d²), 1/d = c+1/4.
    for d, sign in ((1, 1), (2, -1)):
        require(sign*((Q(1, d)-Q(1, 4))**2-Q(1, 4+d*d)) > 0, "root bracket")
    b = [Rational(1, 8), Rational(1, 8), Rational(3, 8), c-Rational(1, 8)]
    J = Matrix([[0, Rational(1, 4), Rational(1, 2), c],
                [Rational(1, 4), 0, Rational(1, 2), c],
                [Rational(1, 2), Rational(1, 2), 0, c+Rational(1, 4)],
                [c, c, c+Rational(1, 4), 0]])
    for i in range(4):
        for j in range(i):
            require(simplify(J[i, j]-b[i]-b[j]) == 0, "additive costs")

    def row_energy(s):
        a, z = sqrt(Rational(1, 2)+s), sqrt(Rational(1, 2)-s)
        G = Matrix([[1, 0, a, z], [0, 1, -z, a], [a, -z, 1, 0], [z, a, 0, 1]])/2
        require(G*G == G and G.trace() == 2, "Slater projection")
        return G.multiply_elementwise(G).multiply_elementwise(J)*Matrix([1, 1, 1, 1])/2

    ref = row_energy(0)
    for s in (Rational(1, 7), -Rational(1, 3), Rational(5, 19), Rational(1, 100)):
        g = row_energy(s)-ref
        require(simplify(sum(g)) == 0, "global cancellation")
        require(simplify(g[0]-s/8*(Rational(1, 2)-c)) == 0, "first site exchange")
    a, p = Q(9, 8), Q(3, 32)
    require(2*a < Q(7, 3), "kinetic cost")
    require(a-2*p-1 == -Q(1, 16) and a-p-1 == Q(1, 32), "step powers")
    print("Radial step: 6 additive costs, 4 Slater comparisons and scaling powers")


def test_exponents():
    nu = Q(1, 1000)  # K = h^{-nu}, h = Z^{-1/3}.
    for power in (nu, 2*nu):
        require(Q(1, 12)-5*power/2 >= Q(1, 16), "nuclear spectral window")
        require(Q(1, 48)-11*power/2 > 0, "nuclear mixed estimate")
    require(Q(3, 5)+nu/4+Q(1, 3) < 1, "global exceptional mass")
    require(Q(3, 4)*(1+Q(1, 6))-1 == Q(-1, 8), "local scale iteration")
    first = 2*nu/3
    steps = 0
    while first < Q(2, 3):
        first *= Q(7, 6)
        steps += 1
    require(steps == 45, "finite iteration length")
    require(Q(1, 2)-Q(21, 2*40) > 0, "auxiliary reference modulus")
    require(Q(1, 2)-Q(7, 2*10) > 0, "Coulomb modulus")
    print(f"Scales: at most {steps} iterations and positive endpoint powers")


if __name__ == "__main__":
    test_mixed()
    test_fourier()
    test_spherical_symbol()
    test_step()
    test_exponents()
