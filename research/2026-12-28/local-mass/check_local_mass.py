"""Finite checks for Local-Fractional-Mass-and-Nonradial-Exchange.tex.

Python 3.10+ and NumPy, no other packages. Run in a writable directory.
Replaces local_mass.csv and local_mass.log. No input data or network.
The calculations are finite tests of identities, not atomic asymptotics.
"""

from __future__ import annotations

import csv
import math
import os
from fractions import Fraction as F
from itertools import product
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from numpy.linalg import norm


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


# Taylor coefficients in 3 variables up to total order three.
# We evaluate at the origin only after differentiating the needed terms.
zero = (0, 0, 0)
axes = range(3)


class Jet:
    def __init__(self, data):
        if isinstance(data, dict):
            self.data = {key: F(value) for key, value in data.items() if value}
        elif isinstance(data, Jet):
            self.data = dict(data.data)
        else:
            self.data = {zero: F(data)} if data else {}

    def value(self):
        return self.data.get(zero, F(0))

    def __add__(self, other):
        out = dict(self.data)
        for key, val in Jet(other).data.items():
            out[key] = out.get(key, 0)+val
        return Jet(out)

    __radd__ = __add__

    def __neg__(self):
        return Jet({key: -val for key, val in self.data.items()})

    def __sub__(self, other):
        return self+-Jet(other)

    def __rsub__(self, other):
        return Jet(other)+(-self)

    def __mul__(self, other):
        out = {}
        other = Jet(other)
        for key, val in self.data.items():
            for key2, val2 in other.data.items():
                k = tuple(a+b for a, b in zip(key, key2))
                if sum(k) <= 3:
                    out[k] = out.get(k, 0)+val*val2
        return Jet(out)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, Jet):
            return self*other.series(-1)
        return self*(F(1)/other)

    def series(self, power):
        """Raise to a rational power for constant term 1, or invert."""
        a = self.value()
        check(a and (a == 1 or power == -1), "power-series normalization")
        p = F(power)
        z = self/a-1
        polynomial = 1+z*(p+z*(p*(p-1)/2 + z*p*(p-1)*(p-2)/6))
        return polynomial*(1/a if power == -1 else 1)

    def derivative(self, j):
        out = {}
        for k, val in self.data.items():
            if k[j]:
                key = list(k)
                key[j] -= 1
                out[tuple(key)] = k[j]*val
        return Jet(out)

    def laplacian(self):
        return sum(self.derivative(j).derivative(j) for j in axes)


def grad(p):
    return [p.derivative(j) for j in axes]


def dot(a, b):
    return sum(c*d for c, d in zip(a, b))


def scalar_zero(p, message):
    check(p.value() == 0, message)


def div_tensor(tensor, i):
    return sum(tensor[i][j].derivative(j) for j in axes)


def oscillator(beta, shift, coeff):
    """A constant-times-Gaussian ground function and 3 first excitations.

    Remove the common Gaussian value at the evaluation point. That
    constant scaling leaves the local multiplier equation unchanged.
    """
    x = [Jet({tuple(int(j == i) for j in axes): 1}) for i in axes]
    y = [x[i]+shift[i] for i in axes]
    exponent = -sum(beta[j]*(x[j]*shift[j]+x[j]*x[j]/2) for j in axes)
    gaussian = 1+exponent*(1+exponent*(F(1, 2)+exponent/6))
    u = [gaussian*coeff[0]]+[gaussian*y[i]*coeff[i+1] for i in axes]
    levels = [sum(beta)]+[sum(beta)+2*beta[i] for i in axes]
    d = [max(levels)-v for v in levels]
    pot = (sum(beta[i]**2*y[i]*y[i] for i in axes)-max(levels))/2
    for p, gap in zip(u, d):
        error = -p.laplacian()+(2*pot+gap)*p
        scalar_zero(error, "oscillator equation")
        for dp in grad(error):
            scalar_zero(dp, "differentiated oscillator equation")

    m = dot(u, u)
    m0 = m.value()
    root = (m/m0).series(F(1, 2))
    w = [p/root for p in u]  # norm squared m0
    g = (sum(dot(grad(p), grad(p)) for p in w)
         +sum(gap*p*p for gap, p in zip(d, w)))/m0
    scalar = pot-root.laplacian()/root/2
    scalar_zero(scalar+g/2, "normalized potential")
    for diff in grad(scalar+g/2):
        scalar_zero(diff, "differentiated normalized potential")
    tensor = [[sum(p.derivative(i)*p.derivative(j) for p in u)
               -m.derivative(i)*m.derivative(j)/m/4 for j in axes]
              for i in axes]
    for i in axes:
        scalar_zero(m*scalar.derivative(i)+div_tensor(tensor, i), "stress")
    return m, scalar, tensor, u[levels.index(max(levels))], pot


def exact_stress(k):
    """Two distinct fields and a third smooth reference potential."""
    beta = [F(1+k, 3), F(5+2*k, 4), F(11+3*k, 5)]
    offset = [F(k, 5), F(-k-1, 4), F(3*k+1, 7)]
    m, um, tm, u, potential_m = oscillator(
        beta, offset, [F(2), F(1, 3), F(2, 5), F(3, 7)])
    q, uq, tq, _, vstar = oscillator(
        [b+F(1, 4) for b in reversed(beta)],
        [c-F(2, 9) for c in offset], [F(1), F(2, 3), F(1, 5), F(7, 6)])
    vref = (potential_m+vstar)/2+F(k, 13)
    w0, a, err = um-uq, (m-q)/m, uq-vref
    t0 = [[tm[i][j]-tq[i][j] for j in axes] for i in axes]
    reduced = [[p/m for p in row] for row in t0]
    invm = m.series(-1)
    omitted = F(0)
    for i in axes:
        rhs = (-div_tensor(reduced, i)+dot(t0[i], grad(invm))
               -a*vref.derivative(i)-(a*err).derivative(i)
               +err*a.derivative(i))
        scalar_zero(w0.derivative(i)-rhs, "pressure difference")
        omitted += abs((err*a.derivative(i)).value())

    # Scale omega by a constant to normalize its Taylor expansion.
    ratio = m/q
    omega = (ratio/ratio.value()).series(F(1, 2))
    v = u/omega
    a1 = [p/omega for p in grad(omega)]
    a0 = -dot(grad(q), a1)/q/2
    shift = F(2*k-1, 9)
    lhs = -v.laplacian()/2+(vref+shift)*v
    rhs = dot(a1, grad(v))+(a0-w0+shift+vref-vstar)*v
    scalar_zero(lhs-rhs, "transformed scalar equation")
    for p in grad(lhs-rhs):
        scalar_zero(p, "gradient of the transformed equation")
    check(omitted > 0, "nontrivial pressure term")
    return omitted


def active(g):
    eig, vec = np.linalg.eigh(g)
    check(eig.min() > -1.e-11 and eig.max() < 1.+1.e-11, "Pauli bounds")
    vec = vec[:, (eig > 1.e-8) & (eig < 1.-1.e-8)]
    return vec @ vec.conj().T


def finite_symmetry(rng):
    """Symmetric site density with a nonsymmetric matrix on a 7-cycle."""
    sites = 7
    x = np.arange(sites)*2.*math.pi/sites
    core = np.kron((np.ones((sites, 1))/math.sqrt(sites)), np.eye(2))
    frame = np.column_stack([np.cos(x), np.sin(x), np.cos(2*x), np.sin(2*x)])
    frame = np.kron(frame*math.sqrt(2./sites), np.eye(2))
    skew = np.kron(np.diag([.5, .45, .3, .2]), np.array([[0., 1.], [-1., 0.]]))
    ortho = np.linalg.qr(rng.normal(size=(8, 8)))[0]
    block = .5*np.eye(8)+1j*(ortho @ skew @ ortho.T)
    g = core @ core.T+frame @ block @ frame.T
    shift = np.kron(np.roll(np.eye(sites), 1, axis=0), np.eye(2))
    rotated = g.copy()
    mean = np.zeros_like(g)
    for _ in range(sites):
        mean += rotated/sites
        rotated = shift @ rotated @ shift.T
    spins = np.trace(mean.reshape(sites, 2, sites, 2), axis1=1, axis2=3)
    averaged = np.kron(spins.real/2., np.eye(2))
    p, q = active(g), active(averaged)
    check(abs(np.trace(p)-6.) < 1.e-10 and abs(np.trace(q)-8.) < 1.e-10,
          "dimension of active spaces")
    err = max(norm(q @ p-p), norm(np.diag(g)-3./sites),
              norm((np.eye(2*sites)-q) @ (g-averaged)))
    comm = norm(shift @ g-g @ shift)
    check(err < 1.e-10 and comm > .1, "inclusion under averaging")
    return err, comm


def cutoff_leakage():
    """Occupation support disjoint from the spatial cutoff."""
    grid = 61
    modes = np.arange(-9, 10)
    waves = np.exp(2j*math.pi*np.outer(np.arange(grid), modes)/grid)
    v = waves @ waves.conj().T/grid
    chi = np.diag((np.arange(grid) < 20).astype(float))
    a = np.diag((np.arange(grid) >= 25).astype(float))
    check(norm(chi @ a) == 0., "disjoint supports")
    leakage = norm(chi @ v @ a)
    check(.1 < leakage <= norm(chi @ v-v @ chi)+1.e-12,
          "local projection commutator cost")
    return leakage


def commutator_lattice(radius):
    """Fermi ball on a three-dimensional torus, multiplier cos(x_1)."""
    def count(rad2):
        if rad2 < 0:
            return 0
        j = math.isqrt(rad2)
        return sum(2*math.isqrt(rad2-m*m)+1 for m in range(-j, j+1))

    r = radius
    disc = count(r*r)
    # Each nonempty transverse integer slice has two boundary edges.
    # The sums count directed jumps, each with squared amplitude 1/4.
    if r <= 32:
        jumps = 0
        for j, k in product(range(-r, r+1), repeat=2):
            inside = np.arange(-r-1, r+2)**2+j*j+k*k <= r*r
            jumps += 2*np.count_nonzero(inside[:-1] != inside[1:])
        check(jumps == 4*disc, "explicit momentum boundary count")
    return r, disc, disc/(r*r), abs(disc/(r*r)-math.pi)


def main():
    rng = np.random.default_rng(410777)
    stress = [exact_stress(k) for k in range(1, 6)]
    symmetry = [finite_symmetry(rng) for _ in range(36)]
    leakage = cutoff_leakage()
    lattice = [commutator_lattice(2**k) for k in range(3, 12)]
    with Path("local_mass.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["radius", "commutator_HS_squared", "ratio_to_radius_squared",
                         "distance_to_pi"])
        for r, disc, ratio, err in lattice:
            writer.writerow([r, disc, f"{ratio:.10f}", f"{err:.10f}"])
    lines = [
        "Checks for Local-Fractional-Mass-and-Nonradial-Exchange.tex",
        f"Distinct pairs of anisotropic oscillator systems  {len(stress)}",
        "Stress, pressure and transformed orbital errors (exact rational jets)  0",
        f"Minimum l1 error without reference product  {float(min(stress)):.6e}",
        f"Equidensity matrices in the finite symmetry check  {len(symmetry)}",
        f"Maximum of three inclusion and density residuals  {max(r[0] for r in symmetry):.6e}",
        f"Minimum commutator with a cyclic shift  {min(r[1] for r in symmetry):.6e}",
        f"Leakage before commuting the support cutoff  {leakage:.6e}",
        f"Torus Fermi radii in local_mass.csv  {len(lattice)}",
        "PASS. Finite identity and scaling tests only."
    ]
    report = "\n".join(lines)+"\n"
    Path("local_mass.log").write_text(report, encoding="utf-8", newline="\n")
    print(report, end="")


if __name__ == "__main__":
    main()
