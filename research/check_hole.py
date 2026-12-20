"""Exact checks for Physical-Hole.tex.

Finite exterior rows, commutators, radial derivatives and exponents are
tested independently of the analytic limiting arguments.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb

from sympy import (I, Matrix, Rational, diff, expand, integrate, simplify,
                   symbols)

from check_blocks import require
from check_nuclear import action, members


def mask(xs):
    return sum(1 << x for x in xs)


def remove(psi, indices, projection=None):
    """Ordered column, with optional projection of each detector."""
    out = psi
    for i in indices:
        acc = {}
        for state, coeff in out.items():
            for pos in members(state) if projection is not None else (i,):
                x, sign = action((state, 1), 1 << pos, False)
                if sign:
                    val = sign*coeff
                    if projection is not None:
                        val *= projection[i, pos]
                    acc[x] = acc.get(x, 0)+val
        out = {s: expand(v) for s, v in acc.items() if expand(v)}
    return out


def contract(bra, ket, phi=None, center=0):
    result = 0
    for s, val in bra.items():
        op = 1 if phi is None else sum(phi[i] for i in members(s))-center
        result += val.conjugate()*op*ket.get(s, 0)
    return expand(result)


def detectors():
    # Walsh orbitals with site phases. Four columns give an integer
    # determinant before division by 8^2.
    n = 8
    labels = range(n)
    occ = (0, 1, 2, 4)
    U = Matrix([[I**x*(-1)**((x & j).bit_count()) for j in occ]
                for x in labels])
    P = U*U.H/8
    require(P*P == P and P != P.T, "complex one-body projection")
    psi = {mask(s): U.extract(s, range(4)).det()/64 for s in combinations(labels, 4)}
    require(contract(psi, psi) == 1, "normalized reference determinant")
    field = [Rational(x*x+1, x+2) for x in labels]
    mean = sum(field[i]*P[i, i] for i in labels)
    transformed = P*Matrix.diag(*field)*P
    require(contract(psi, psi, field, mean) == 0, "original-sector centering")
    count = complex_count = singular_count = 0
    for j in range(1, 5):
        subsets = list(combinations(labels, j))
        sets = subsets[::max(1, len(subsets)//11)]+[tuple([2]*j)]
        columns = {xs: remove(psi, xs) for xs in sets}
        for xs in sets:
            require(remove(psi, xs, P) == columns[xs],
                    "projection before every removal")
            for ys in sets:
                M = P.extract(xs, ys)
                bare = contract(columns[ys], columns[xs])
                centered = contract(columns[ys], columns[xs], field, mean)
                require(bare == M.det(), "ordered minors")
                derivative = sum(M.cofactor(i, k)*transformed[x, y]
                                 for i, x in enumerate(xs)
                                 for k, y in enumerate(ys))
                require(centered == -derivative, "cofactor sign with deleted row")
                by_pair = sum(field[z]*(contract(remove(columns[ys], [z]),
                                                  remove(columns[xs], [z]))
                                        -P[z, z]*bare) for z in labels)
                require(centered == by_pair, "centering in the original state")
                if xs == ys and bare != 0:
                    require(centered <= 0, "conditional field has negative sign")
                count += 1
                complex_count += int(centered != centered.conjugate())
                singular_count += int(bare == 0 and centered != 0)
    require(complex_count > 0 and singular_count > 0, "nontrivial off-diagonal cases")
    return count, complex_count, singular_count


def stationarity():
    # Commutator identity before imposing the eigenvector equation.
    labels = range(6)
    charge = 3
    basis = [mask(x) for x in combinations(labels, charge)]
    psi = {s: (s % 7-3)+I*(s % 5-2) for s in basis}
    h = Matrix(6, 6, lambda i, k: i*k+I*(i-k)+int(i == k))
    w = Matrix(6, 6, lambda i, k: Rational(1, 1+abs(i-k)))
    total = {s: sum(w[i, k] for i, k in combinations(members(s), 2))*v/charge
             for s, v in psi.items()}
    for s, v in psi.items():
        for k in members(s):
            for i in labels:
                out, sign = action(action((s, 1), 1 << k, False), 1 << i, True)
                if sign:
                    total[out] += sign*h[i, k]*v
    cols = [remove(psi, [i]) for i in labels]
    cols_h = [remove(total, [i]) for i in labels]
    g = Matrix(6, 6, lambda i, k: contract(cols[k], cols[i]))
    comm = h*g-g*h
    for i in labels:
        for k in labels:
            exact = contract(cols[k], cols_h[i])-contract(cols_h[k], cols[i])
            pair = sum((w[i, z]-w[k, z])*contract(remove(cols[k], [z]),
                                                   remove(cols[i], [z]))
                       for z in labels)
            require(expand(charge*(exact-comm[i, k])-pair) == 0,
                    "total and one-particle commutators")


def radial():
    r, s, k, kp, lam, u, v, alpha = symbols("r s k kp lam u v alpha", positive=True)
    # θ is the angle of (λ u', k u) and u''=-(k/λ)^2 u.
    cross = lam*v*(kp*u+k*v)-k*u*(-k**2*u/lam)
    target = (k/lam)*(lam**2*v**2+k**2*u**2)+kp*lam*u*v
    require(simplify(cross-target) == 0, "Pruefer phase derivative")
    require(simplify(2*alpha/r**2+r*diff(alpha/r**2, r)) == 0,
            "centrifugal cancellation")
    # Reconstruct q independently from the normalized l=1 shell.
    from sympy import assoc_laguerre
    for n in range(1, 25):
        p = assoc_laguerre(n-1, 1, 2*s/n)/n**4
        q = 0
        if n > 1:
            a = Rational(4, n**4*(n-1)*n*(n+1))
            q = 3*a*s*comb(n+1, 3)*assoc_laguerre(n-2, 3, 2*s/n)/n**2
        require(expand(q+p+diff(p, s)-p/n) == 0, "dipole shell derivative")
    # Newton and dipole angular means by the separation variable.
    for small, large in ((s, r), (r, s)):
        a, b = large-small, large+small
        m0 = (b-a)/(2*r*s)
        m1 = ((r**2+s**2)*(b-a)-(b**3-a**3)/3)/(4*r**2*s**2)
        require(simplify(m0-1/large) == 0, "angular mean")
        require(simplify(m1-small/(3*large**2)) == 0, "dipole mean")
    require(integrate(s-s**2/r, (s, 0, r)) == r**2/6, "radial self-field")
    pp, ip = symbols("pp ip")
    coefficient = 4*pp/3-2*pp/3+4*(pp/2-ip)/3
    require(simplify(coefficient-4*(pp-ip)/3) == 0, "response at a pole")
    upper = integrate((1-2*s/5)**2, (s, 0, 1))+Rational(1, 4)
    require(upper == Rational(271, 300) and upper < 1, "strict lower constant")


def powers():
    for j in (1, 2, 3, 4, 11, 41, 1000):
        rho = F(1, 6*(3*j+2))
        beta = F(1, 18*(3*j+2))
        delta = F(1, 72*(3*j+4))
        require(F(1, 12)-rho*F(3*j, 2) == rho, "point detector cost")
        require(rho/3 == beta and beta > delta, "logarithms fit the rate")
    for s in (F(0), F(2, 3)):
        e = s-F(1, 3)
        cutoff = F(2, 3)-s
        require(e <= s/2 and cutoff >= 0, "annulus energy scale")
        require(3*s/2+e+cutoff/2 == 2*s, "last positive bounded block")
        require(1+e-cutoff == 2*s, "two high tails")
    require(F(2, 3)-F(2, 3) == 0 and F(4, 3)-2 < 0,
            "long-wave field variance")
    require(F(11, 8) == F(5, 8)+F(3, 4) < 2,
            "mixed trace with force weight")
    require(F(1, 12)/4/3 > F(1, 504), "Fock C1 comparison")


def main():
    total, off, singular = detectors()
    stationarity()
    print(f"PASS  {total} centered ordered fields, including {off} complex "
          f"and {singular} singular nonzero cofactors")
    print("PASS  all 36 off-shell one-particle commutator entries")
    radial()
    powers()
    print("PASS  24 hydrogenic dipoles, phase, response, strict positivity "
          "and scale balances")


if __name__ == "__main__":
    main()
