"""Finite algebra and spectral checks for Cusp-Response. Uses SymPy and mpmath.

The continuum estimates, the true ground-state input, and the signs of the
individual angular coefficients are outside this independent model.
"""
from itertools import combinations, product

import mpmath as mp
import sympy as sp


def require(ok, label):
    if not ok:
        raise ValueError(label)


def radial():
    r, t = sp.symbols("r t", positive=True)
    unpack = lambda sign: sp.expand(3*t**2*((r+t)**3 - (sign*(r-t))**3)/(6*r*t))
    conditional = sp.expand(sp.integrate(unpack(1), (t, 0, r))
                            + sp.integrate(unpack(-1), (t, r, 1)))
    mean = lambda fn: sp.integrate(3*r**2*fn, (r, 0, 1))
    mu = mean(conditional)
    v0 = 2*mean(r**2)-mu**2
    v1 = mean((conditional-mu)**2)
    residual = v0-2*v1
    require(conditional == sp.Rational(3, 4)+r**2/2-r**4/20, "angular integral")
    require((mu, v0, v1, residual) == tuple(
        sp.Rational(a, b) for a, b in ((36, 35), (174, 1225),
                                       (548, 40425), (4646, 40425))), "moments")
    print(f"radial moments: mean {mu}, total {v0}, marginal {v1}, residual {residual}")
    return mu, v1, residual


def orbitals():
    e = sp.Symbol("E")
    coeff = {0: sp.S.One, -1: sp.S.Zero}
    for k in range(1, 10):
        coeff[k] = sp.expand(-2*(coeff[k-1]+e*coeff[k-2])/(k*(k+1)))
    require(all(sp.expand(coeff[k]-v) == 0 for k, v in enumerate(
        (1, -1, (1-e)/3, (4*e-1)/18, (1-10*e+6*e**2)/180))), "s orbital")
    c0, c2, c4 = sp.symbols("c0 c2 c4")
    z = sp.Symbol("z", positive=True)
    prescribed = sp.Matrix([c0, c2/z**2, c4/z**4])
    count = 0
    for ns in combinations(range(1, 7), 3):
        energies = [-sp.Rational(1, 2*n*n) for n in ns]
        series = sp.Matrix([[coeff[k].subs(e, a) for a in energies] for k in range(10)])
        mat = series[::2, :][:3, :]
        require(mat.det() != 0, "interpolation determinant")
        weights = mat.inv()*prescribed
        fitted = [sp.expand(z**k*t) for k, t in enumerate(series*weights)]
        require(fitted[:5:2] == [c0, c2, c4], "even coefficients")
        for k in (1, 3, 5, 6, 7, 8, 9):
            require(fitted[k].is_polynomial(z) and fitted[k].subs(z, 0) == 0,
                    "unwanted terms after scaling")
        count += 1
    print(f"hydrogen recurrence: {count} exact triples through degree nine")


class Pair:
    """One constant, one radial, three angular modes per spin."""
    modes = 5
    one = 2*modes
    labels = tuple(combinations(range(one), 2))
    two = len(labels)

    @classmethod
    def wedge(cls, i, j):
        v = sp.zeros(cls.two, 1)
        if i != j:
            v[cls.labels.index(tuple(sorted((i, j))))] = 1 if i < j else -1
        return v

    @classmethod
    def reduce(cls, s):
        # Compute twice the partial trace directly in the exterior basis.
        out = sp.zeros(cls.one)
        for (row, col), value in s.todok().items():
            i, j = cls.labels[row]
            k, l = cls.labels[col]
            if j == l:
                out[i, k] += value
            if j == k:
                out[i, l] -= value
            if i == l:
                out[j, k] -= value
            if i == k:
                out[j, l] += value
        return out

    def __init__(self):
        w, n = self.wedge, self.modes
        self.const = w(0, n)
        self.marginal = w(1, n) + w(0, n+1)
        self.entangled = w(1, n+1)
        self.singlet = sp.zeros(self.two)
        self.triplet = sp.zeros(self.two)
        for i in range(2, n):
            left, right = w(i, n), w(0, n+i)
            self.singlet += outer(left+right)/2
            self.triplet += outer(left-right)/2 + outer(w(0, i)) + outer(w(n, n+i))
        self.p = sp.diag(*([1]+[0]*(n-1))*2)
        self.radial = sp.diag(*([0, 1]+[0]*(n-2))*2)
        self.linear = sp.eye(self.one)-self.p-self.radial

    def blocks(self, a, b, r1, d1, dd, ls, lt, mean):
        e = self.const
        r = r1*self.marginal
        d = d1*self.marginal+dd*self.entangled
        l = ls*self.singlet+lt*self.triplet
        phi = a*r+b*d+mean*e
        base = -a*outer(e)
        cross = phi*e.T+e*phi.T
        small = -a*outer(r)-b*(r*d.T+d*r.T)+l
        # Arbitrary second-order diagonal and off-diagonal terms. Their
        # absence from the second-order distance ratio is tested below.
        full = small+7*outer(e)+3*(e*self.entangled.T+self.entangled*e.T)
        return (base, cross, full), d, l

    def exact(self):
        a = sp.Symbol("a", positive=True)
        b, r1, d1, dd, ls, lt, mean = sp.symbols("b r1 d1 dd ls lt mean", real=True)
        (s0, s1, s2), d, angular = self.blocks(a, b, r1, d1, dd, ls, lt, mean)
        require(self.singlet**2 == self.singlet and self.triplet**2 == self.triplet
                and self.singlet*self.triplet == sp.zeros(self.two), "angular subspaces")
        require((self.singlet.trace(), self.triplet.trace()) == (3, 9), "multiplicities")
        q = outer(self.const)
        qc = sp.eye(self.two)-q
        pc = sp.eye(self.one)-self.p
        a0, a1, a2 = [-self.reduce(t) for t in (s0, s1, s2)]
        require(s0 == -a*q and a0 == a*self.p, "constant pair contraction")
        for s, x in zip((s0, s1, s2), (a0, a1, a2)):
            require(sp.expand(x.trace()+2*s.trace()) == 0, "trace balance")
        e_pair = qc*(s2+s1*q*s1/a)*qc
        e_cov = pc*(-a2+a1*self.p*a1/a)*pc
        expected = b**2/a*d1**2*self.radial+(ls+3*lt)*self.linear/2
        require((e_pair-b**2/a*outer(d)-angular).applyfunc(sp.expand) ==
                sp.zeros(self.two), "pair Schur complement")
        require((e_cov-expected).applyfunc(sp.expand) == sp.zeros(self.one),
                "one-body Schur complement")
        print(f"exact exterior algebra: {self.one} spin orbitals, {self.two} pairs, "
              "both symbolic Schur complements")

    def ratios(self, mu, var, res):
        mp.mp.dps = 78
        step = sp.Rational(1, 10**12)
        a, b = sp.Rational(13, 7), sp.Rational(5, 9)
        mean = a*sp.Rational(3, 2)+b*mu
        count = 0
        error = mp.mpf("0")
        for ls, lt in product((-3, 0, 1, 3), (-1, 0, 1)):
            (s0, s1, s2), _, _ = self.blocks(a, b, sp.Rational(1, 5), sp.sqrt(var),
                                             sp.sqrt(res), ls, lt, mean)
            s = s0+step*s1+step**2*s2
            cov = -self.reduce(s)
            trace = as_mp(s.trace())
            ns, nc = spectral_norm(s), spectral_norm(cov)
            m = abs(trace)+ns+nc
            d = abs(trace+as_mp(cov.trace()))+ns
            require(abs((m/4-as_mp(a))/as_mp(step)+2*as_mp(mean)) < mp.mpf("1e-9"),
                    "linear cusp coefficient")
            got = (d/m-mp.mpf("0.5"))/as_mp(step)**2
            expected = (b**2/a*res+3*(max(ls, 0)+3*max(lt, 0)-max(ls+3*lt, 0)))/(4*a)
            error = max(error, abs(got-as_mp(expected)))
            require(error < mp.mpf("1e-9"), "quadratic ratio coefficient")
            count += 1
        print(f"direct eigenvalue checks: {count} angular sign cases, "
              f"maximum coefficient error {mp.nstr(error, 5)} at R=1e-12")


def outer(v):
    return v*v.T


def as_mp(a):
    return mp.mpf(str(sp.N(a, mp.mp.dps+2)))


def spectral_norm(matrix):
    # Trace norm of a Hermitian matrix. Drop only rows and columns that
    # vanish identically, then diagonalize independently of Schur reduction.
    keep = sorted({i for i, j in matrix.todok()})
    a = mp.matrix([[as_mp(matrix[i, j]) for j in keep] for i in keep])
    return mp.fsum(abs(t) for t in mp.eigsy(a, eigvals_only=True))


if __name__ == "__main__":
    data = radial()
    orbitals()
    model = Pair()
    model.exact()
    model.ratios(*data)
