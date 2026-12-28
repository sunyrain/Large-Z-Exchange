"""Exact checks for Kohn-Sham potentials near an atomic nodal plane.

Use Python 3.10 or later, standard library only. The ionic tests use finite
surrogate systems, never fitted data or a numerical atomic wavefunction.
"""

from csv import writer
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path


def require(test, message):
    if not test:
        raise ArithmeticError(message)


# Angular polynomials in three real Cartesian variables. Compute the sphere
# operator from the sum of squares of the infinitesimal rotation fields.
def combine(*items):
    result = {}
    for scale, poly in items:
        for power, value in poly.items():
            result[power] = result.get(power, Q(0)) + scale * value
    return {p: a for p, a in result.items() if a}


def monomial_times(poly, i):
    terms = {}
    for power, value in poly.items():
        new_power = list(power)
        new_power[i] += 1
        terms[tuple(new_power)] = value
    return terms


def partial(poly, i):
    terms = {}
    for power, value in poly.items():
        if power[i]:
            new_power = list(power)
            new_power[i] -= 1
            terms[tuple(new_power)] = power[i] * value
    return terms


def rotate(poly, i, j):
    return combine((1, monomial_times(partial(poly, j), i)),
                   (-1, monomial_times(partial(poly, i), j)))


def angular(poly):
    return combine(*[(-1, rotate(rotate(poly, i, j), i, j))
                     for i, j in [(0, 1), (1, 2), (2, 0)]])


def evaluate(poly, xyz):
    x, y, z = xyz
    return sum((value * x**i * y**j * z**l
                for (i, j, l), value in poly.items()), Q(0))


def apply_inverse(block, pair):
    a, b, c = block
    det = a*b - c*c
    require(a > 0 and det > 0, "The dipole block must be positive")
    x, y = pair
    return ((b*x - c*y)/det, (a*y - c*x)/det)


def ionic_test(lam, k, charge, block, gap_even, couplings, quadrupole):
    """Two odd dipole triplets and a Cartesian rank-two even tensor.

    The two triplets are mixed by the same real gap block on each axis.
    B2 couples the ground state to the triplets. B3 couples it to the
    tensor. For either multipole the complementary diagonal block is zero.
    The leading ground amplitude has been divided by its angular constant.
    """
    base = {(0, 0, 1): Q(1)}
    odd = [('d', i, j) for i, j in product(range(3), range(2))]
    even = [('q', i, j) for i, j in product(range(3), repeat=2)]
    states = odd + even
    b = [-k, charge/k]
    b.append((b[1]**2 - b[1] - 2)/(2*k))
    W = {}

    def forcing(n, state):
        kind, i, j = state
        if n == 2 and kind == 'd':
            return combine((2*lam*couplings[j], monomial_times(base, i)))
        if n == 3 and kind == 'q':
            quadratic = monomial_times(monomial_times(base, i), j)
            isotropic = [(Q(-1, 3), monomial_times(monomial_times(base, a), a))
                         for a in range(3) if i == j]
            return combine((quadrupole, combine((1, quadratic), *isotropic)))
        return {}

    for n in range(2, 6):
        source = {}
        for state in states:
            terms = [(-1, forcing(n, state))]
            if n-2 in W:
                earlier = W[n-2][state]
                terms.extend([((n-2)*(n-1) + 2, earlier), (-1, angular(earlier))])
            for l, value in enumerate(b):
                j = n-1-l
                if j in W:
                    terms.append((-2*j*value, W[j][state]))
            source[state] = combine(*terms)
        W[n] = {state: combine((1/gap_even, source[state])) for state in even}
        a, b0, c = block
        det = a*b0 - c*c
        for i in range(3):
            d0, d1 = ('d', i, 0), ('d', i, 1)
            W[n][d0] = combine((b0/det, source[d0]), (-c/det, source[d1]))
            W[n][d1] = combine((a/det, source[d1]), (-c/det, source[d0]))

    d1 = apply_inverse(block, couplings)
    d2 = apply_inverse(block, d1)
    d3 = apply_inverse(block, d2)
    s8 = 16*lam**2 * sum(a*a for a in d2)
    s9 = 384*k*lam**2 * sum(a*b1 for a, b1 in zip(d2, d3))
    require(s8 > 0 and s9 > 0, "Dipole coefficients must be positive")
    directions = [(Q(1), Q(0), Q(0)), (Q(3,5), Q(4,5), Q(0)),
                  (Q(5,13), Q(-12,13), Q(0))]
    for direction in directions:
        amplitudes = {
            n: {s: evaluate(W[n][s], direction) for s in states} for n in W
        }
        require(all(not amplitudes[n][s] for n in [2, 3] for s in states),
                "Unexpected early equatorial contribution")
        require(not any(amplitudes[4][s] for s in even), "Parity failure")
        require(any(amplitudes[5][s] for s in even), "Missing tensor correction")
        measured8 = sum(amplitudes[4][s]**2 for s in states)
        measured9 = 2*sum(amplitudes[4][s]*amplitudes[5][s] for s in states)
        require((measured8, measured9) == (s8, s9),
                "Recurrence and reduced-resolvent products disagree")
    return s8, s9, len(directions)


def gaussian_test(k, n):
    # Psi_G = sum_j c_j r^(j+3/2) xi^(2j+2).
    def coefficient(j):
        return (-k/2)**j/factorial(j)
    power = 2*n + 4
    radial = 2*k*(n + Q(3,2))*coefficient(n)
    transverse = (power*(power-1) - 2*(power-1))*coefficient(n+1)
    require(radial + transverse == 0, "Gaussian adjoint identity failed")


def barrier_test(j, r, xi, eta, drift):
    # Direct Cartesian differentiation of r^a z^b, with z=r xi.
    p = Q(1,3)
    a, b = (1-j)*p, -p
    z = r*xi
    lap = (a*(a+1) + 2*a*b)/r**2 + b*(b-1)/z**2
    dr = drift*(a+b)/r
    angular_part = 2*eta*b*(1-xi**2)/z**2
    reduced = -p*((2*eta-1-p)/z**2 + j*drift/r +
                  (j-1-2*eta-p*(j*j-1))/r**2)
    require(lap + dr + angular_part == reduced, "Barrier derivative failed")


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c


def profile_test(slope, z):
    # Factored second-order Taylor coefficients of
    # (1+i z)^((1+kappa)/2) (1-i z)^((1-kappa)/2), divided by its value.
    # This complex orbital has modulus sqrt(1+z^2) and argument kappa atan z.
    first, second = [], []
    for sign in (1, -1):
        exponent = (1+sign*slope)/2
        ratio = (z/(1+z*z), Q(sign)/(1+z*z))
        first.append(tuple(exponent*a for a in ratio))
        second.append(tuple(exponent*(exponent-1)*a/2
                            for a in multiply(ratio, ratio)))
    cross = multiply(*first)
    quotient = tuple(2*(a+b+c) for a, b, c in zip(*second, cross))
    target = ((1-slope**2)/(1+z*z)**2, Q(0))
    require(quotient == target, "Scaled orbital equation failed")


def main():
    rows = []
    directions = 0
    for lam, k, block, couplings in product(
        [Q(1,20), Q(1,64)], [Q(2,5), Q(1,2), Q(4,7)],
        [(Q(3,2), Q(2), Q(-1,3)), (Q(3), Q(1,2), Q(1,7)),
         (Q(1,2), Q(4,3), Q(0))],
        [(Q(1), Q(-2,3)), (Q(5,4), Q(2,9))]
    ):
        charge, gap_even, quadrupole = 1-4*lam, Q(7,3), Q(5,6)*lam
        s8, s9, count = ionic_test(lam, k, charge, block,
                                   gap_even, couplings, quadrupole)
        directions += count
        rows.append([lam, k, charge, *block, gap_even, *couplings,
                     quadrupole, s8, s9, count])

    ng = nb = np = 0
    for k, n in product([Q(2,5), Q(1,2), Q(4,7)], range(40)):
        gaussian_test(k, n)
        ng += 1
    for args in product([0,4,5], [Q(10), Q(43), Q(10**5)],
                        [Q(1,5), Q(1,100), Q(1,10**9)],
                        [Q(7,8), Q(9,10), Q(1)],
                        [Q(-1), Q(-4,5), Q(-7,6)]):
        barrier_test(*args)
        nb += 1
    for slope, z in product([Q(0), Q(1,99), Q(1,4), Q(1,2), Q(8,9),
                             Q(99,100), Q(1)], [Q(i,7) for i in range(-56,57)]):
        profile_test(slope, z)
        np += 1

    with Path("equator.csv").open("w", encoding="utf-8", newline="") as file:
        table = writer(file, lineterminator="\n")
        table.writerow(["lambda", "k", "Q", "gap11", "gap22", "gap12", "gap_even",
                        "d1", "d2", "quadrupole", "sigma8", "sigma9", "directions"])
        table.writerows(rows)
    report = (
        "Exact rational checks completed\n"
        f"Finite ionic models = {len(rows)}\n"
        f"Equatorial evaluations through order nine = {directions}\n"
        f"Gaussian adjoint coefficients = {ng}\n"
        f"Barrier derivative evaluations = {nb}\n"
        f"Complex orbital identities = {np}\n"
        "All compared differences vanish exactly.\n"
        "Models are synthetic. No atomic constants or decay rates are fitted.\n"
    )
    Path("equator.log").write_bytes(report.encode("utf-8"))
    print(report, end="")


if __name__ == "__main__":
    main()
