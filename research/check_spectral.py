"""Finite checks for Spectral-Response, with SymPy and mpmath.

The radial matrices in the final experiment contain only finitely many
bound shells. Their smallest eigenvalues give examples for the restricted
maps and do not determine the eigenvalues of the full hydrogen compression.
"""
from itertools import combinations
from math import factorial
from random import Random

import mpmath as mp
import sympy as sp


def require(ok, what):
    if not ok:
        raise ValueError(what)


def energy(n):
    return -sp.Rational(1, 2*n*n)


def polynomial(ell, n):
    """Exact coefficient list after extracting r^(ell+1) exp(-r/n)."""
    coeff = [sp.S.One]
    for j in range(1, n-ell):
        coeff.append(coeff[-1]*sp.Rational(2*(ell+j-n), n*j*(j+2*ell+1)))
    return coeff


def d2(ell, n):
    return (sp.Rational(4**(ell+1), n**3*factorial(2*ell+1)**2) *
            sp.prod(1-sp.Rational(i*i, n*n) for i in range(1, ell+1)))


def regular(ell, z, degree):
    coeff = [sp.S.One]
    for j in range(1, degree+1):
        two = coeff[j-2] if j >= 2 else 0
        coeff.append(-2*(coeff[j-1]+z*two)/(j*(j+2*ell+1)))
    return coeff


def hydrogen():
    count = 0
    for n in range(1, 11):
        for ell in range(n):
            b = polynomial(ell, n)
            sq = sp.S.Zero
            for p, u in enumerate(b):
                for q, v in enumerate(b):
                    d = p+q+2*ell+2
                    sq += u*v*factorial(d)*sp.Rational(n, 2)**(d+1)
            require(d2(ell, n)*sq == 1, "exact radial normalization on the half-line")
            coeff = regular(ell, energy(n), 18)
            for j, a in enumerate(coeff):
                direct = sum(b[i]*(-sp.Rational(1, n))**(j-i)/factorial(j-i)
                             for i in range(min(j+1, len(b))))
                require(a == direct, "regular solution recurrence")
            count += 1
    print(f"radial normalization: {count} channels, exact integrals and series through degree 18")


def moments():
    rng = Random(52589)
    examples = 0
    for ell in (0, 1, 4, 9):
        for k in range(1, 9):
            z = [energy(ell+1+i) for i in range(k)]
            b = [sp.Rational(rng.randint(-9, 9), i+2) for i in range(k)]
            coeffs = [regular(ell, t, 2*k+4) for t in z]
            f = [sum(w*t for w, t in zip(b, row)) for row in zip(*coeffs)]
            mu = []
            for j in range(k):
                mu.append(f[0])
                require(mu[j] == sum(c*t**j for c, t in zip(b, z)), "H^j moments")
                f = [-f[i+1]-(i+2)*(i+2*ell+3)*f[i+2]/2 for i in range(len(f)-2)]
            vandermonde = sp.Matrix([[t**j for t in z] for j in range(k)])
            require(vandermonde.inv()*sp.Matrix(mu) == sp.Matrix(b), "moment inversion")
            for i, t in enumerate(z):
                prod = sp.prod(abs(t-u) for u in z if u != t)
                bound = sp.Rational(factorial(i)*factorial(k-1-i), (ell+k)**(3*(k-1)))
                require(prod >= bound, "node denominator")
            examples += 1
    print(f"radial extraction: {examples} exact moment systems with separation bounds")


def angular():
    for m in range(101):
        count = sum(2*(2*ell+1) for ell in range(m+1)
                    for j in range((m-ell)//2+1))
        require(count == (m+1)*(m+2)*(m+3)//3, "spin and angular count")
    print("spin multiplicities: 101 degree cutoffs")


def annihilation(dim, particle_count, orbital):
    before = tuple(combinations(range(dim), particle_count))
    after = tuple(combinations(range(dim), particle_count-1))
    a = sp.zeros(len(after), len(before))
    for j, lab in enumerate(before):
        if orbital in lab:
            i = lab.index(orbital)
            a[after.index(lab[:i]+lab[i+1:]), j] = (-1)**i
    return a


def car():
    rng = Random(62406)
    spatial = 3
    dim = 2*spatial
    trials = 0
    for count in (2, 3, 4):
        a = [annihilation(dim, count, i) for i in range(dim)]
        b = [annihilation(dim, count-1, i) for i in range(dim)]
        for _ in range(3):
            weights = (sp.Rational(2, 7), sp.Rational(5, 7))
            g = sp.zeros(dim)
            col = sp.zeros(spatial)
            for mixing in weights:
                psi = sp.Matrix([rng.randint(-4, 4) + sp.I*rng.randint(-2, 2)
                                 for _ in range(a[0].cols)])
                weight = mixing/sp.expand((psi.H*psi)[0])
                one = [op*psi for op in a]
                ref = b[spatial]*one[0]
                for i in range(dim):
                    for j in range(dim):
                        g[i, j] += weight*sp.expand((one[j].H*one[i])[0])
                for i in range(spatial):
                    for j in range(spatial):
                        col[i, j] += weight*sp.expand((ref.H*b[j+spatial]*one[i])[0])
            up = (g[:spatial, :spatial]-col*col.H).applyfunc(sp.expand)
            down = (g[spatial:, spatial:].conjugate()-col.H*col).applyfunc(sp.expand)
            require(up.is_positive_semidefinite and down.is_positive_semidefinite,
                    "opposite-spin column domination")
            require(g.trace() == count, "particle count")
            trials += 1
    print(f"CAR domination: {trials} exact complex mixed states, both spins")


def as_mp(x):
    return mp.mpf(int(sp.numer(x)))/int(sp.denom(x))


def gram(ell, k):
    """First k bound states on the unit ball, integrated in closed form."""
    ns = range(ell+1, ell+k+1)
    data = []
    for n in ns:
        d = mp.sqrt(as_mp(d2(ell, n)))
        data.append([d*as_mp(x) for x in polynomial(ell, n)])
    matrix = mp.matrix(k)
    for i, n in enumerate(ns):
        for j in range(i+1):
            a = mp.mpf(1)/n+mp.mpf(1)/(ell+j+1)
            # Integral of r^j exp(-a r) on [0,1], by integration by parts.
            ex = mp.exp(-a)
            integrals = [(1-ex)/a]
            for d in range(1, 2*ell+3+i+j):
                integrals.append((d*integrals[-1]-ex)/a)
            value = mp.fsum(u*v*integrals[p+q+2*ell+2]
                            for p, u in enumerate(data[i]) for q, v in enumerate(data[j]))
            matrix[i, j] = matrix[j, i] = value
    return matrix


def spectral_examples():
    samples = [(0, 4), (0, 8), (0, 12), (4, 5), (6, 7), (12, 1), (20, 1)]
    results = []
    for ell, k in samples:
        values = []
        for prec in (275, 340):
            with mp.workdps(prec):
                mat = gram(ell, k)
                ev = mp.eigsy(mat, eigvals_only=True)[0]
                require(0 < ev < 1, "finite restricted Gram eigenvalue")
                values.append(-mp.log(ev))
        with mp.workdps(60):
            require(abs(values[0]-values[1]) < mp.mpf("1e-45"), "precision stability")
            w = ell+2*(k-1)
            scaled = values[1]/(4*w*mp.log(w+2))
            results.append((ell, k, mp.nstr(values[1], 10), mp.nstr(scaled, 8)))
    print("finite Gram eigenvalues: (ell, k, -log(lambda_min), ratio to 4w log(w+2))")
    for line in results:
        print(line)


if __name__ == "__main__":
    hydrogen()
    moments()
    angular()
    car()
    spectral_examples()
