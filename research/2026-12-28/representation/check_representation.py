"""Finite consistency checks for Atomic-Kohn-Sham-Potentials.tex.

Python 3.10+, standard library only. All generated files are written to cwd.
Numerical quadrature is a diagnostic, never an input to a theorem.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import product
from math import cos, pi
from pathlib import Path
import csv

getcontext().prec = 75
ZERO, ONE = D(0), D(1)
lines = []


def note(line):
    lines.append(line)
    print(line)


def check_filling():
    delta = Fraction(1, 6)
    cost = 1 - delta / 5 + 2 * delta / (15 * (1 - delta))
    kappa = Fraction(299, 300)
    assert cost == Fraction(149, 150)
    assert cost < kappa < 1
    assert 1 / kappa - 1 == Fraction(1, 299)
    note(f"filling cost <= {cost}, initial exponent = {1/kappa}")


def check_repulsion():
    # Fix R=1. A pair of lengths a,b and a relative cosine z is sufficient.
    # Use strict inequalities at the boundary, where zero is an allowed choice.
    strict, flat = 0, 0
    radii = [Fraction(j, 4) for j in range(1, 13)]
    cosines = [Fraction(j, 16) for j in range(-16, 17)]
    for a, b, z in product(radii, radii, cosines):
        if a == b and z == 1:
            continue
        value = (a > 1) * (a - b*z) + (b > 1) * (b - a*z)
        assert value >= 0
        if value > 0:
            strict += 1
        else:
            flat += 1
    note(f"pair numerator tests = {strict+flat}, positive = {strict}, zero = {flat}")


def check_multiplet():
    """Exact l=1 compression ratios on a finite set of rational axes."""
    minimum = [Fraction(2), Fraction(2)]
    count = 0
    # Householder reflections give real orthonormal triples.
    for xyz in product(range(-4, 5), repeat=3):
        norm = sum(v*v for v in xyz)
        if norm == 0:
            continue
        a, b, axis = [[int(i == j) - Fraction(2*xyz[i]*xyz[j], norm)
                       for i in range(3)] for j in range(3)]
        overlap = (4*axis[0]**2 + axis[1]**2)/5
        minimum[0] = min(minimum[0], (1-overlap)*Fraction(3, 2))
        for sign in [-1, 1]:
            # |< (2 e1+i e2)/sqrt(5), (a +/- i b)/sqrt(2)>|^2
            overlap = ((2*a[0]+sign*b[1])**2 + (sign*2*b[0]-a[1])**2)/10
            minimum[1] = min(minimum[1], (1-overlap)*Fraction(3, 2))
        count += 3
    assert minimum == [Fraction(3, 10), Fraction(3, 20)]
    note(f"l=1 orbital weight checks = {count}, min ratios = {minimum[0]}, {minimum[1]}")


def gauss_legendre(order, low, high):
    """Positive-weight Gauss--Legendre rule, Newton refinements in Decimal."""
    assert order % 2 == 0
    mid, half = (high + low) / 2, (high - low) / 2
    nodes = []
    for i in range(1, order // 2 + 1):
        x = D(str(cos(pi*(i-.25)/(order+.5))))
        for _ in range(20):
            p0, p1 = ONE, x
            for j in range(2, order+1):
                p0, p1 = p1, ((2*j-1)*x*p1 - (j-1)*p0)/j
            grad = order*(p0-x*p1)/(1-x*x)
            step = p1/grad
            if abs(step) < D("1e-68"):
                break
            x -= step
        else:
            raise ArithmeticError("Newton iteration did not converge")
        w = 2*half/((1-x*x)*grad*grad)
        nodes += [(mid-half*x, w), (mid+half*x, w)]
    assert abs(sum(w for x, w in nodes)-(high-low)) < D("1e-60")
    assert abs(sum(w*x**4 for x, w in nodes)-(high**5-low**5)/5) < D("1e-58")
    return nodes


def hooke_shell(r, snodes):
    # Opposite-spin singlet amplitude exp(-(x^2+y^2)/4)*(1+|x-y|/2).
    # Unnormalized spatial amplitude. All terms divide out 16*pi^2.
    # Compute D via u'^2-u*u'' before using the radial equation.
    # The other three terms are direct derivatives of the radial operator.
    dval = ext = angular = rep = ZERO
    for s, w in snodes:
        z = r*s
        upper = (-(r*r+(r-s)**2)/2).exp()
        lower = (-(r*r+(r+s)**2)/2).exp()
        # Gaussian-weighted moments of t^j on [-1,1], t=(x-y).x/(s*r)
        i0 = (upper - lower)/z
        i1 = (upper + lower - i0)/z
        i2 = i0 - 2*i1/z
        p = 1 + s/2
        b = w*r*r
        dval += b*((1/(r*r)+ONE/2)*s*s*p*p*i0
                   +s*s*i2/4 - p*s*(i0-i2)/2)
        ext += b*r*s*s*p*p*i0/2
        angular -= b*s*s*(i0-i2)/(2*r)
        rep -= 2*b*p*p*i1
    return dval, ext, angular, rep


def test_hooke(order, a, b):
    snodes = gauss_legendre(order, ZERO, D(24))
    radial = gauss_legendre(order, a, b)
    delta = hooke_shell(a, snodes)[0] - hooke_shell(b, snodes)[0]
    values = [ZERO]*3
    for r, w in radial:
        terms = hooke_shell(r, snodes)[1:]
        for k, val in enumerate(terms):
            values[k] += w*val
    assert values[0] > 0 > values[1] and values[2] < 0
    return (delta, *values, abs(delta-sum(values)))


def hydrogen(r):
    # Unit nuclear charge with the interaction switched off, 1s^2 and
    # one electron distributed over 2s and 2p with total weights 1/3, 2/3.
    # Each tuple contains occupation, L=l(l+1), delta=-2*shifted energy,
    # p, p', p'' computed by differentiating explicit exponential polynomials.
    vals = []
    for a, ell, delta, alpha, b0, b1 in [
        (D(2), 0, D(".75"), ONE, D(2), ZERO),
        (ONE/3, 0, ZERO, ONE/2, 2/D(8).sqrt(), -1/D(8).sqrt()),
        (D(2)/3, 2, ZERO, ONE/2, ZERO, 1/D(24).sqrt()),
    ]:
        e = (-alpha*r).exp()
        p, d, dd = b0*r+b1*r*r, b0+2*b1*r, 2*b1
        vals.append((a, ell, delta, p*e, (d-alpha*p)*e,
                     (dd-2*alpha*d+alpha*alpha*p)*e))
    f2 = sum(a*p*p for a, ell, delta, p, d, dd in vals)
    q = -sum(a*p*d for a, ell, delta, p, d, dd in vals)/f2
    ff = sum(a*(d*d+p*dd) for a, ell, delta, p, d, dd in vals)/f2 - q*q
    mean = sum(a*p*p*(delta+ell/(r*r)) for a, ell, delta, p, d, dd in vals)/f2
    var = ZERO
    for i, (a, ell, delta, p, d, dd) in enumerate(vals):
        for b, ell2, delta2, y, dy, ddy in vals[:i]:
            var += a*b*(d*y-p*dy)**2/f2**2
    v = (ff-mean-var)/2
    residual = abs(v-(-1/r+ONE/8))
    return q, q*q-ff, mean, var, residual


def main():
    check_filling()
    check_repulsion()
    check_multiplet()
    note("Hooke singlet, r in [0.25,4], s cutoff 24, common factor 16*pi^2 omitted")
    rows = []
    for order in [32, 48, 64, 80]:
        for a, b in [(D(".25"), ONE), (ONE, D(4))]:
            vals = test_hooke(order, a, b)
            note(f"order {order:2d} shell {a}..{b} residual = {vals[-1]:.4E}")
            if order == 80:
                assert vals[-1] < D("1e-32")
            rows.append([order, a, b, *(f"{v:.40E}" for v in vals)])
    with Path("representation.csv").open("w", encoding="ascii", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["order", "a", "b", "D_a_minus_D_b", "trap", "angular",
                         "repulsion", "absolute_residual"])
        writer.writerows(rows)
    maximum = ZERO
    for k in range(-24, 157):
        r = D(2)**(D(k)/12)
        values = hydrogen(r)
        maximum = max(maximum, values[-1])
        if k in [0, 12, 48, 120]:
            q, qp, mean, var, err = values
            note(f"hydrogenic r={r:.5f} q={q:.9f} q'={qp:.9f} "
                 f"mean={mean:.9e} variance={var:.9e}")
    assert maximum < D("1e-66")
    note(f"181 independent-particle inversion checks, max residual = {maximum:.4E}")
    note("PASS. These finite consistency tests do not prove the continuum statements.")
    Path("representation.log").write_text("\n".join(lines)+"\n", encoding="ascii",
                                          newline="\n")


if __name__ == "__main__":
    main()
