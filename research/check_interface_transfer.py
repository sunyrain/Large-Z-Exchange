"""Finite phase-space and normalization checks for Interface-Transfer.tex.

The checks are independent of the differential and spectral estimates.
"""
from fractions import Fraction as Q

import mpmath as mp
import sympy as sp


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def discrete_fermi_ball(transfer):
    """Momentum shifts, both signs, a nontrivial smooth cutoff and two spins."""
    radius = 2
    width = transfer+4
    size = 2*width+1
    points = range(-width, width+1)

    def shift(k):
        return sp.SparseMatrix(size, size,
                               {(p+k+width, p+width): 1
                                for p in points if abs(p+k) <= width})

    def diagonal(f):
        return sp.SparseMatrix.diag(*[f(p) for p in points])

    def divisor(k):
        result = sp.SparseMatrix(size, size, {})
        for p in points:
            if abs(p) <= 3:
                gap = sp.Rational((p+k)**2-p*p, 2)
                check(gap > 0, "positive aperture")
                result[p+k+width, p+width] = j[p+width, p+width]/gap
        return result

    q = diagonal(lambda p: int(abs(p) <= radius))
    energy = diagonal(lambda p: sp.Rational(p*p-6, 2))
    j = diagonal(lambda p: sp.Rational(1, 3) if abs(p) == 3
                 else int(abs(p) <= radius))
    f = shift(transfer)
    d = (3+sp.I)*f.H+(3-sp.I)*f
    b = divisor(transfer)-divisor(-transfer).H
    eye = sp.SparseMatrix.eye(size)
    check(j*f*j == sp.zeros(size), "nonintersection")
    check(f == f*j+j*f+(eye-j)*f*(eye-j), "projection expansion")
    check(energy*b-b*energy == f*j+j*f, "commutator inversion")
    check((q*(d*b-b*d)).trace() == (d*(b*q-q*b)).trace(), "cyclic sign")
    sample = 2*(q*(d*b-b*d)).trace()
    reference = 4*(3+sp.I)*sum(sp.Rational(2, (p+transfer)**2-p*p)
                                 for p in range(-radius, radius+1))
    check(sp.expand(sample-reference) == 0, "spin and adjoint count")
    return sample


def response():
    """Compare the polar integral with the slice and closed formulas."""
    mp.mp.dps = 65
    largest = mp.mpf(0)
    count = 0
    for k in (mp.mpf("0.5"), mp.mpf("1.875")):
        for z in (1+mp.mpf("1e-8"), mp.mpf("1.03"), mp.mpf("1.25"),
                  mp.mpf("2"), mp.mpf("7.5"), mp.mpf("1000")):
            r = 2*k*z
            # Polar coordinates about the momentum transfer.
            polar = mp.quad(
                lambda p: p*mp.log((r/2+p)/(r/2-p)), [0, k/2, k])
            polar *= 4*2*mp.pi/((2*mp.pi)**3*r)
            cut = mp.quad(lambda u: (k*k-u*u)/(u+r/2), [-k, 0, k])
            cut /= 2*mp.pi**2*r
            closed = k/(2*mp.pi**2)*(1+(1-z*z)/(2*z)*mp.log((z+1)/(z-1)))
            check(closed > 0, "positive response")
            largest = max(largest, abs(cut/closed-1), abs(polar/closed-1))
            count += 1
    check(largest < mp.mpf("1e-50"), "normalization")
    return count, mp.nstr(largest, 6)


def symbolic():
    k, r, u = sp.symbols("k r u", positive=True)
    primitive = r*u/2-u*u/2+(k*k-r*r/4)*sp.log(u+r/2)
    check(sp.simplify(sp.diff(primitive, u)-(k*k-u*u)/(u+r/2)) == 0,
          "slice antiderivative")
    x = sp.symbols("x")
    # Here x=1/z. The first two terms are a check against large-shift loss.
    shape = 1+(x-1/x)*sp.atanh(x)
    check(sp.series(shape, x, 0, 6).removeO() ==
          2*x**2/3+2*x**4/15, "large shift asymptotics")
    return sp.series(shape, x, 0, 6)


def powers():
    s = Q(1, 200)
    for d in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4)):
        column = -Q(3, 2)+d/2
        energy = -Q(1, 2)+2*s-d/2
        check(column+energy+1+2*s == -1+4*s, "slice power")
    check(-1-1+1+2*s == -1+2*s, "bottom slice")
    check(-Q(1, 2)-1+1 == -Q(1, 2), "smoothed field")
    check(3-6+2+1 == 0, "singular term")
    check((-Q(3, 2)-Q(5, 2))/2 == -2, "interpolated derivative")
    check(-2+1+2*s == -1+2*s, "divergence pairing")
    return -1+2*s, -1+4*s


if __name__ == "__main__":
    for transfer in (7, 8, 12):
        print("Discrete response", transfer, discrete_fermi_ball(transfer))
    print("Integral comparisons and maximum relative discrepancy", *response())
    print("Large transfer shape", symbolic())
    print("Illustrative bottom and intermediate powers", *powers())
