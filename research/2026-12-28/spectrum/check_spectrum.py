"""Independent finite checks for the occupied five-electron spectrum.

Standard library, Python 3.10 or later. Coefficients, orbital populations,
and all derivatives in the test are checked with rational arithmetic.
"""

from csv import writer
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path


def require(result, label):
    if not result:
        raise ArithmeticError(label)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def times(x, a):
    return tuple(x*y for y in a)


class Jet:
    """Value, three Cartesian derivatives, and the trace of the Hessian."""

    def __init__(self, value, grad=(0, 0, 0), lap=0):
        self.v = Q(value)
        self.g = tuple(Q(x) for x in grad)
        self.l = Q(lap)

    def __add__(self, b):
        b = convert(b)
        return Jet(self.v+b.v, plus(self.g, b.g), self.l+b.l)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self)+b

    def __mul__(self, b):
        b = convert(b)
        return Jet(self.v*b.v,
                   plus(times(self.v, b.g), times(b.v, self.g)),
                   self.l*b.v + 2*dot(self.g, b.g) + self.v*b.l)

    __rmul__ = __mul__

    def power(self, p, value):
        # value = self.v ** p, separately known to be rational.
        p = Q(p)
        value = Q(value)
        require(self.v > 0 and self.v**p.numerator == value**p.denominator,
                "rational power")
        return Jet(value, times(value*p/self.v, self.g),
                   value*p*(self.l/self.v+(p-1)*dot(self.g, self.g)/self.v**2))

    def __truediv__(self, b):
        b = convert(b)
        return self*b.power(-1, 1/b.v)


def convert(x):
    return x if isinstance(x, Jet) else Jet(x)


def omega(u, v):
    z = 1+u*u+v*v
    return (2*u/z, 2*v/z, (2-z)/z)


def formulas(d, w, r, case):
    # Manufacture an affine radial dependence at the test radius.
    # The differentiation identities are independent of the atomic ODE.
    A, B, ar, br = case
    x = [Jet(r*w[i], [int(i == j) for j in range(3)]) for i in range(3)]
    R = sum(t*t for t in x).power(Q(1, 2), r)
    unit = [t/R for t in x]
    q = sum(di*z*z for di, z in zip(d, unit))
    n = (A+(R-r)*ar)*q + (B+(R-r)*br)*(1-q)
    tau = q*(1-q)
    J = tau/(1+R*tau)
    h = next(Q(j, 32) for j in range(1, 33) if Q(j, 32)**4 > tau.v)
    eps = h**4-tau.v
    require(0 < eps <= Q(1, 4), "regularizer")
    K = 31
    a = 1+(tau+eps).power(Q(3, 4), h**3)+K*J

    def drift(z):
        return r*r*(z.l+dot(z.g, n.g)/n.v)

    s = q.v
    t = tau.v
    D = (A-B)/n.v
    dr = (ar*s+br*(1-s))/n.v
    grad_q2 = 4*(sum((dj*wj)**2 for dj, wj in zip(d, w))-s*s)
    grad_t2 = (1-2*s)**2*grad_q2
    At = (1-2*s)*(2-6*s+D*grad_q2)-2*grad_q2
    require(grad_t2 == r*r*dot(tau.g, tau.g), "tau gradient")
    require(At == drift(tau), "tau drift")
    require(grad_t2 <= 4*t and abs(At) <= 10, "angular bounds")
    if t <= Q(1, 256):
        require(At >= Q(3, 2), "angular lower bound")
    L = 1+r*t
    Lj = r*r*J.v**2*(2*J.v-2/r-dr) + At/L**2 - 2*r*grad_t2/L**3
    require(drift(J) == Lj, "mixed radial barrier")
    La = Q(3, 4)/h*(At-grad_t2/(4*h**4)) + K*Lj
    require(drift(a) == La, "regularized barrier")
    for di, wi, z in zip(d, w, unit):
        Lz = -2*wi + 2*wi*(di-s)*D
        require(drift(z) == Lz, "coordinate")
        if wi > 0:
            require(Lz >= -4*wi, "coordinate lower bound")
        b = z-Q(1, 8)
        cross = (Q(3, 4)/h+K/L**2)*(1-2*s)*2*(di-s)*wi
        reduced = (b.v**2*La + 2*a.v*b.v*Lz + 2*a.v*(1-wi**2)
                   + 4*b.v*cross)
        require(drift(a*b*b) == reduced, "full comparison derivative")


def diagonal_ensembles(weights):
    # A systematic sample gives three spin modes for each u in [0,1).
    end = [Q(0)]
    for x in weights:
        end.append(end[-1]+x)
    require(end[-1] == 3, "three electrons")
    split = sorted(set([Q(0), Q(1)] + [x % 1 for x in end]))
    table = {state: Q(0) for state in combinations(range(8), 3)}
    for l, h in zip(split, split[1:]):
        u = (l+h)/2
        state = tuple(i for i in range(8)
                      if any(end[i] <= u+k < end[i+1] for k in range(3)))
        require(len(state) == 3, "determinant size")
        table[state] += h-l
    require(sum(table.values()) == 1 and min(table.values()) >= 0, "mixture")
    for i, x in enumerate(weights):
        require(sum(y for state, y in table.items() if i in state) == x, "marginal")
    return sum(x > 0 for x in table.values())


def main():
    def gamma(t):
        c2 = 2*((t-809747)/393660)**2
        return c2/(1+c2)

    scale = 10**18
    lo = isqrt(733174301809*scale**2)
    g_lo, g_hi = gamma(Q(lo, scale)), gamma(Q(lo+1, scale))
    require(0 < g_lo < g_hi < Q(1, 2), "hydrogenic separation")
    require(Q(1, 8)-Q(1, 18) == Q(5, 72), "hydrogenic gap")
    charges = [(i, j, 12-i-j) for i in range(13) for j in range(13-i)]
    ds = [tuple(Q(x, 12) for x in t) for t in charges]
    table = []
    for d in ds:
        # Rational test value inside the certified interval, not a charge.
        g = (g_lo+g_hi)/2
        one_spin = [1-g]+[(g+(1-g)*x)/2 for x in d]
        require(sum(one_spin) == Q(3, 2), "shell trace")
        minimum = min(min(x, 1-x) for x in one_spin)
        require(minimum >= g_lo/2, "interior of feasible body")
        support = diagonal_ensembles([x for x in one_spin for _ in range(2)])
        table.append([*d, support])
    with Path("spectrum.csv").open("w", encoding="utf-8", newline="") as f:
        out = writer(f, lineterminator="\n")
        out.writerow(["d1", "d2", "d3", "determinants_in_test_mixture"])
        out.writerows(table)

    directions = [omega(Q(i, 5), Q(j, 5)) for i, j in
                  [(0, 0), (0, 5), (5, 0), (3, 4), (2, -3), (1, 1),
                   (1, 21), (1, 512), (5, -9), (4000, 3)]]
    selected = [ds[j] for j in [0, 1, 6, 12, 13, 20, 40, 46, 60, 90]]
    cases = [(Q(1), Q(1), Q(-1), Q(-1)), (Q(1), Q(1, 2**64), Q(-1), Q(1)),
             (Q(3, 5), Q(8), Q(-3), Q(-7, 4))]
    count = 0
    for args in product(selected, directions, [Q(16), Q(256), Q(10**8)], cases):
        formulas(*args)
        count += 1

    def rigorous_string(x, upper):
        den = 10**16
        z = -(-x*den // 1) if upper else x*den // 1
        return f"0.{z:016d}"

    report = [
        "All exact checks passed",
        f"gamma in ({rigorous_string(g_lo, False)}, {rigorous_string(g_hi, True)})",
        "Hydrogen gap after shell two = 5/72",
        f"Rational angular and radial configurations = {count}",
        f"Full Cartesian comparison derivatives = {3*count}",
        f"Three-electron active mixtures with exact marginals = {len(table)}",
        "Finite checks do not determine Z0 or the uniform spectral gap."
    ]
    data = "\n".join(report)+"\n"
    Path("spectrum.log").write_bytes(data.encode("utf-8"))
    print(data, end="")


if __name__ == "__main__":
    main()
