"""Finite algebra in Free-Mixtures.tex.  All comparisons are exact.

The actual mixtures use free densities from covariance odds. The predictions
use complementary minors and occupation inversion from check_mode instead.
The finite systems here are not atomic ground states.
"""
from itertools import combinations, product
import sympy as sp
from check_mode import insertion, labels, wedge
from check_slater import odds_law

Q, I = sp.Rational, sp.I
PHASES = (1, -1, I, -I)


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def eq(a, b, name):
    require((a-b).applyfunc(sp.expand).is_zero_matrix, name)


def projector(x):
    return (x*x.H).expand()


def state_ok(c):
    eq(c, c.H, "self adjoint")
    for a in (c, sp.eye(c.rows)-c):
        # Singular exterior modes are allowed. Check all principal minors.
        for k in range(1, c.rows+1):
            for j in combinations(range(c.rows), k):
                require(a.extract(j, j).det().expand() >= 0, "principal minor")
    require((sp.eye(c.rows)-c).det().expand() > 0, "odds exist")


class Mixture:
    def __init__(self, c, dc):
        self.c, self.dc = c, dc
        self.total, self.nterms = 0, 0
        self.base = odds_law(c)
        self.change = [sp.zeros(x.rows) for x in self.base]
        self.mean = sp.zeros(c.rows)

    def add(self, weight, increment):
        require(weight >= 0, "positive mixture")
        if weight == 0:
            return
        self.nterms += 1
        self.total += weight
        require(self.total < 1, "mass left on the base")
        new = (self.c+increment).expand()
        state_ok(new)
        for k, block in enumerate(odds_law(new)):
            self.change[k] += weight*(block-self.base[k])
        self.mean += weight*increment

    def low1(self, a, f, s):
        self.add(abs(a)/s, sp.sign(a)*s*projector(f))

    def low2(self, a, f, g, s):
        mat = s*(projector(f)+sp.sign(a)*projector(g))
        for sign in (1, -1):
            self.add(abs(a)/(2*s*s), sign*mat)

    def compare(self, first, second, name):
        eq(self.mean, self.dc*first, name+" mean")
        lin = insertion(self.c, first, 1)
        quad = insertion(self.c, second, 2)
        for k, actual in enumerate(self.change):
            eq(actual, self.dc*(lin[k]+quad[k]), name+" sector "+str(k))
        require(sum(a.trace() for a in self.change).expand() == 0, name+" normalization")
        return self.nterms, len(self.change)


def data(k, vacuum):
    eye = sp.eye(k+2)
    z = eye[:k, 0]+I*eye[:k, k-1]
    base = sp.eye(k)/3+projector(z)/16
    high = sp.zeros(2) if vacuum else sp.diag(Q(1, 79), Q(1, 101))
    f, g = eye[:, 0], eye[:, 1]
    x, y = eye[:, k], eye[:, k+1]
    u, v = (3*x+4*I*y)/5, (4*I*x+3*y)/5
    col = sp.Matrix.hstack(f, g, u, v)
    eq(col.H*col, sp.eye(4), "pair orthogonality")
    return sp.diag(base, high), f, g, u, v


def trans(u, v, f, g):
    a = wedge(u, v)*wedge(f, g).H
    return (a+a.H).expand()


def one(k, vacuum, b):
    base, f, g, u, _ = data(k, vacuum)
    dc, s, eps = b**10, b/16, b*b
    mix = Mixture(base, dc)
    v = (3*f-4*I*g)/5
    for z, t in product(PHASES, repeat=2):
        x, y = eps*u+z*f, v+t*g
        a = sp.re(z*t)/8
        mix.add(dc*abs(a)/(eps*s**2), s*(projector(x)+sp.sign(a)*projector(y)))
    mix.low1(-dc/(eps*s), f, s)
    return mix.compare(eps/s*projector(u), trans(u, v, f, g), "one exterior")


def two(k, vacuum, b):
    base, f, g, u, v = data(k, vacuum)
    dc, s, lam = b**10, b/16, Q(1, 12)
    mix = Mixture(base, dc)
    for z in PHASES:
        x = f+b*z*u
        y = g+b*sp.conjugate(z)*v
        mix.add(dc/(4*lam**2*b**2), lam*(projector(x)+projector(y)))
    for h in (f, g):
        mix.low1(-dc/(lam*b*b), h, s)
        mix.low1(dc, h, s)
    mix.low2(-dc/(b*b), f, g, s)
    bal = (projector(u)+projector(v))/lam
    for j in range(k):
        direction = sp.eye(k+2)[:, j]
        mix.low1(-2*dc/(lam*k), direction, s)
        bal -= 2*projector(direction)/(lam*k)
    require(bal.trace().expand() == 0, "linear trace balance")
    pair = trans(u, v, f, g)+projector(wedge(u, g))+projector(wedge(f, v))
    pair += b**2*projector(wedge(u, v))
    return mix.compare(bal+projector(f)+projector(g), pair, "two exterior")

def vacuum_block(k):
    base, _, g, u, _ = data(k, True)
    lin = insertion(base, projector(g), 1)
    quad = insertion(base, projector(wedge(u, g)), 2)
    low = insertion(base[:k, :k], projector(g)[:k, :k], 1)
    high = projector(u)[k:, k:]
    entries = 0
    for d in range(k+3):
        target = sp.zeros(lin[d].rows)
        if 1 <= d <= k+1:
            ids = {a: i for i, a in enumerate(labels(k, d-1))}
            for i, x in enumerate(labels(k+2, d)):
                for j, y in enumerate(labels(k+2, d)):
                    if x[-1] >= k and y[-1] >= k and x[:-1] in ids and y[:-1] in ids:
                        target[i, j] = low[d-1][ids[x[:-1]], ids[y[:-1]]]*high[x[-1]-k, y[-1]-k]
        eq(lin[d]+quad[d], target, "vacuum block")
        entries += target.rows**2
    return entries


def test_budget():
    tested = 0
    for k in range(1, 65):
        for r in list(range(400*(k+1), 400*(k+2)))+[1000000]:
            m = r//200
            require(1+96*m+k <= r, "component count")
            tested += 1
    return tested


if __name__ == "__main__":
    for test in (one, two):
        records = [test(k, vac, Q(1, 2*k)) for k, vac in product((2, 3), (False, True))]
        print(test.__name__, "nonbase components and sector comparisons", *map(sum, zip(*records)))
    print("Vacuum cancellation matrix entries", sum(vacuum_block(k) for k in [2, 3]))
    print("Component budgets", test_budget())
    print("PASS free mixture identities")
