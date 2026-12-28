"""Independent finite checks for the five-electron one-centre manuscript.

Python 3.10+, standard library. The cone tests use a synthetic density.
No finite computation here determines a threshold nuclear charge.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
import csv

getcontext().prec = 65
zero, one = D(0), D(1)
lines = []


def log(message):
    print(message)
    lines.append(message)


def shell():
    # Friesecke--Goddard, arXiv:0807.0628, Theorem 3.1 and Table 2.
    # Bound the two squared coefficients by enclosing the inner square roots.
    specs = [(3, 59049, 2, 1509308377, 69821, 4),
             (2, 393660, 1, 733174301809, 809747, 5)]
    cs = []
    for q, den, scale, n, sub, bound in specs:
        lo, hi = scale*isqrt(n)-sub, scale*(isqrt(n)+1)-sub
        assert 0 < lo < hi and q*hi*hi*bound*bound < den*den
        cs.append(-D(q).sqrt()*(scale*D(n).sqrt()-sub)/den)
    c4, c5 = cs
    gamma = c5*c5/(1+c5*c5)
    log(f"c4 = {c4:.15f}, c5 = {c5:.15f}")
    log(f"transverse occupation per spin = {gamma/2:.15f}")
    # Uncoupled modes 1s, 2s, p_z, p_x, p_y, each up then down.
    def det(*occupied):
        return sum(1 << i for i in occupied)
    phi = {det(0, 1, 2, 3): one, det(0, 1, 4, 5): c4/D(3).sqrt(),
           det(0, 1, 6, 7): c4/D(3).sqrt(), det(0, 1, 8, 9): c4/D(3).sqrt()}
    psi = {det(0, 1, 2, 3, 4): one, det(0, 1, 4, 6, 7): c5/D(2).sqrt(),
           det(0, 1, 4, 8, 9): c5/D(2).sqrt()}
    for vec in [phi, psi]:
        norm = sum(c*c for c in vec.values()).sqrt()
        for mask in vec:
            vec[mask] /= norm
    occ = []
    tau = []
    for j in range(10):
        bit = 1 << j
        nj = contracted = zero
        for mask, c in psi.items():
            if mask & bit:
                nj += c*c
                parity = (mask & (bit-1)).bit_count() % 2
                contracted += (-1)**parity * c * phi.get(mask-bit, zero)
        occ.append(nj)
        tau.append(contracted)
    assert all(tau[j] == 0 for j in range(10) if j != 4)
    common = ((1+c4*c4)*(1+c5*c5)).sqrt()
    assert abs(tau[4]-(1+(D(2)/3).sqrt()*c4*c5)/common) < D("1e-60")
    rows = [sum(occ[j:j+2]) for j in range(0, 10, 2)]
    target = [D(2), 2/(1+c5*c5), one, gamma, gamma]
    assert max(abs(a-b) for a, b in zip(rows, target)) < D("1e-60")
    assert abs(sum(occ)-5) < D("1e-60")
    lower = (1-abs(c4*c5))/common
    ratio = lower/(3*rows[1]+sum(rows[2:])).sqrt()
    assert tau[4] >= lower > 0 and ratio > D(".3")
    log("spin-summed weights 1s, 2s, 2p_z, 2p_x, 2p_y = "
        +", ".join(f"{val:.12f}" for val in rows))
    log(f"ground-ion contraction, consistent phases = {tau[4]:.15f}")
    log(f"phase-independent lower bound = {lower:.15f}")
    log(f"lower bound on limiting |p_0|/f_0 = {ratio:.15f}")
    # Illustrative enclosure for the exponent, not a finite-Z assertion.
    assert Fraction(5, 2) - Fraction(96, 51) < Fraction(3, 4)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


class Jet:
    """Store one value, the three first derivatives, and the Laplacian."""
    def __init__(self, value, gradient=None, lap=zero):
        self.v = D(value)
        self.grad = tuple(gradient) if gradient is not None else (zero,)*3
        self.lap = lap

    @staticmethod
    def lift(value):
        return value if isinstance(value, Jet) else Jet(value)

    def __neg__(self):
        return Jet(-self.v, (-g for g in self.grad), -self.lap)

    def __add__(self, other):
        b = self.lift(other)
        return Jet(self.v+b.v, (x+y for x, y in zip(self.grad, b.grad)),
                   self.lap+b.lap)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = self.lift(other)
        g = (self.v*y+b.v*x for x, y in zip(self.grad, b.grad))
        return Jet(self.v*b.v, g, self.v*b.lap+b.v*self.lap+2*dot(self.grad, b.grad))

    __rmul__ = __mul__

    def chain(self, value, first, second):
        return Jet(value, (first*x for x in self.grad),
                   first*self.lap+second*dot(self.grad, self.grad))

    def __pow__(self, exponent):
        p = D(exponent)
        assert self.v > 0
        v = self.v**p
        return self.chain(v, p*v/self.v, p*(p-1)*v/(self.v*self.v))

    def __truediv__(self, other):
        return self * self.lift(other)**(-1)

    def __rtruediv__(self, other):
        return self**(-1) * other

    def exp(self):
        v = self.v.exp()
        return self.chain(v, v, v)


def cone(s, alpha, height, distance, fraction):
    # Constants of one model comparison. Translate the radial exponential
    # by a fixed constant to avoid underflow. This does not change the drift.
    M, p, d, a = D(8), one/3, D(200), one/8
    outer = s+distance
    t_mix = fraction/outer**4
    x0 = alpha*s
    y0 = (s*s-x0*x0-height*height).sqrt()
    x, y, z = [Jet(v, [D(i == j) for i in range(3)])
               for j, v in enumerate((x0, y0, height))]
    r = (x*x+y*y+z*z)**D(".5")
    u, xi = x/r, z/r
    A = (s-r).exp()
    B = A/r**4
    mean = (A+2*B)/3
    A, B = (1-t_mix)*A+t_mix*mean, (1-t_mix)*B+t_mix*mean
    m = A*xi*xi+B*(1-xi*xi)
    h = 1-(M/(r*z))**p
    J, H = (u-one/2)**2, h**2
    F = 1+d*r**D("-.5")
    K = (1-(a*(r-outer)).exp())**2
    W = J*H*F*K
    direct = W.lap+dot(m.grad, W.grad)/m.v

    # Independently expand the radial and spherical operators.
    b = height/s
    radial = dot(m.grad, [alpha, y0/s, b])/m.v
    eta = 1-B.v/m.v
    assert -2 < radial < D("-.5") and eta >= D(7)/8
    t = (M/(s*height))**p
    dh = 2*p*t/s
    LH0 = p*t*((2*eta-1-p)/height**2+2*radial/s+(1-2*eta-3*p)/s**2)
    LH = 2*(1-t)*LH0+2*p*p*t*t*(3/s**2+1/height**2)
    LJ = (2*(1-alpha**2)-4*(1+eta)*alpha*(alpha-one/2))/s**2
    LJH = J.v*LH+H.v*LJ-8*(alpha-one/2)*(1-t)*p*alpha*t/s**2
    f1p = -d/(2*s**D("1.5"))
    LF = -d/(4*s**D("2.5")) + radial*f1p
    e = (-a*distance).exp()
    kp = -2*a*e*(1-e)
    LK = 2*a*e*((-radial-2/s-a)*(1-e)+a*e)
    expanded = (K.v*F.v*LJH + J.v*H.v*(K.v*LF+F.v*LK+2*kp*f1p)
                + 4*J.v*(1-t)*dh*(kp*F.v+K.v*f1p))
    residual = abs(direct-expanded)/max(abs(expanded), D("1e-40"))
    assert direct > 0 and residual < D("1e-43")
    return direct, residual


def main():
    shell()
    results = []
    count = 0
    for exponent in (5, 6, 7, 8):
        s = D(10)**exponent
        heights = [D(8)*D("1.0001")/s, D(32)/s, one, s.sqrt()/5, s.sqrt(), s/20]
        cases = product([D(".50001"), D(".51"), D(".7"), D(".98")], heights,
                        [D(".01"), one, D(500)], [zero, one])
        vals = [cone(s, *p) for p in cases]
        count += len(vals)
        minval = min(a for a, b in vals)
        error = max(b for a, b in vals)
        log(f"model radius 1e{exponent}, tests {len(vals)}, "
            f"min L(W) = {minval:.5E}, max relative error = {error:.5E}")
        results.append([exponent, len(vals), f"{minval:.16E}", f"{error:.16E}"])
    assert count == 576
    with Path("boron.csv").open("w", encoding="ascii", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["log10_model_radius", "cases", "min_LW", "max_relative_error"])
        w.writerows(results)
    log("PASS. Model drift and finite orbital tests do not certify the theorem or a charge threshold.")
    Path("boron.log").write_text("\n".join(lines)+"\n", encoding="ascii", newline="\n")


if __name__ == "__main__":
    main()
