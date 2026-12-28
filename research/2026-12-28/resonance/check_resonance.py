#!/usr/bin/env python3
"""Exact checks for Resonant-Ordered-Pairs.tex. Python 3.10+, no dependencies.

All polynomials use ascending integer coefficients. All radial and angular
integrals, occupation probabilities and exchange energies are rational.
Only the normalized decimal columns use real logarithms.
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, lcm
from pathlib import Path
from decimal import Decimal, localcontext
import csv


def require(test: bool, where: str) -> None:
    if not test:
        raise ArithmeticError(where)


def conv(p, q):
    """Polynomial product."""
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                r[i + j] += x * y
    return tuple(r)


def scale(p, k):
    return tuple(k * v for v in p)


def derivative(p):
    return tuple(i * p[i] for i in range(1, len(p)))


@cache
def minus(n):
    """(1-s)^n."""
    return tuple((-1)**j * comb(n, j) for j in range(n + 1))


@cache
def lcd(n):
    return lcm(*range(1, n + 1))


def moment(p, j=0):
    """Integral on [0,1] after multiplication by s^j."""
    d = lcd(len(p) + j)
    return F(sum(v * (d // (i + j + 1)) for i, v in enumerate(p)), d)


def polynomial_mode(A, ell):
    """Jacobi factor J(s) at s=1/(1+r/R)."""
    k = 2 * ell + 1
    n = A - k
    # P_n^(k,k)(1-2s) from its finite hypergeometric series.
    p = [comb(n + k, n)]
    for i in range(n):
        a = -p[-1] * (n - i) * (n + 2 * k + 1 + i)
        b = (k + i + 1) * (i + 1)
        require(a % b == 0, "Jacobi recursion")
        p.append(a // b)
    g = gcd(*p)
    p = tuple(a // g for a in p)

    # Check the original radial zero equation coefficient by coefficient.
    # U(s)=s^ell (1-s)^(ell+1) J(s) is the reduced radial function.
    u = (0,) * ell + conv(minus(ell + 1), p)
    a = conv((0, 0) + minus(2), derivative(derivative(u)))
    b = conv((0,) + scale(minus(2), 2), derivative(u))
    c = conv((-ell * (ell + 1), A * (A + 1), -A * (A + 1)), u)
    require(len(a) == len(b) == len(c), "radial degrees")
    require(all(i + j + k == 0 for i, j, k in zip(a, b, c)), "radial ODE")
    # |\mathrm{d}(r/R)|=s^-2 ds. The normalized reduced density is
    # s^(2 ell-2) (1-s)^(2 ell+2) J(s)^2 / norm.
    norm = moment(conv(minus(2 * ell + 2), conv(p, p)), 2 * ell - 2)
    require(norm > 0, "radial normalization")
    return p, norm


def triangle(outer, bo, inner, bi):
    """Integrate s^bo outer(s) w^bi inner(w) over 0<s<w<1.

    bi may equal -2. Integrate s first, so no term diverges.
    """
    require(bo >= 0 and bo + bi + 2 > 0, "endpoint powers")
    d = lcd(bo + len(outer))
    h = [(d // (i + bo + 1)) * p for i, p in enumerate(outer)]
    return moment(conv(h, inner), bo + bi + 1) / d


@cache
def ang(a, b, j):
    """Half the integral of P_a P_b P_j on [-1,1]."""
    if j < abs(a - b) or j > a + b or (a + b + j) % 2:
        return F(0)
    u = (a + b + j) // 2
    d = [u - a, u - b, u - j]
    val = F(factorial(u)**2, factorial(2 * u + 1))
    for z in d:
        val *= comb(2 * z, z)
    return val


@cache
def legendre(n):
    """Coefficients of 2^n P_n(x), from Rodrigues' formula."""
    p = [0] * (n + 1)
    for i in range(n // 2 + 1):
        p[n - 2 * i] = (-1)**i * comb(n, i) * comb(2 * n - 2 * i, n)
    return tuple(p)


def angular_checks(max_ell):
    """Independently verify the polynomial expansion of P_a P_b."""
    count = 0
    for a in range(1, max_ell + 1):
        for b in range(1, a + 1):
            v = conv(legendre(a), legendre(b))
            g = [F(0)] * len(v)
            for j in range(a - b, a + b + 1, 2):
                c = ang(a, b, j) * (2 * j + 1) * (2**(a + b - j))
                for i, p in enumerate(legendre(j)):
                    if p:
                        g[i] += c * p
                count += 1
            require(tuple(g) == v, "Legendre product")
    return count


def occupation_checks():
    for d in (3, 8):
        n = comb(2 * d, d)
        names = range(2 * d)
        parts = list(combinations(names, 2))
        occupations = [0] * (2 * d)
        pairs = dict.fromkeys(parts, 0)
        for occ in combinations(names, d):
            for i in occ:
                occupations[i] += 1
            for q in combinations(occ, 2):
                pairs[q] += 1
        require(all(2 * z == n for z in occupations), "one-point occupation")
        target = F(d - 1, 2 * (2 * d - 1))
        require(all(F(z, n) == target for z in pairs.values()), "joint occupation")


def compute(m):
    A = 2 * m
    indices = range(1, m)
    d = m * m - 1
    core = sum(2 * (2 * ell + 1) * max(A - 2 * ell - 1, 0) for ell in range(m + 2))
    require(core == (4 * m**3 + 2 * m) // 3, "negative index")
    require(sum(2 * ell + 1 for ell in indices) == d, "zero multiplicity")
    Z = core + d
    radius = F(A * (A + 1), 2 * Z)
    modes = {ell: polynomial_mode(A, ell) for ell in indices}
    exchange = direct = F(0)
    for a in indices:
        pa, na = modes[a]
        for b in range(1, a + 1):
            pb, nb = modes[b]
            weight = F((2 * a + 1) * (2 * b + 1) * (2 if a != b else 1), 1) / (na * nb)
            p = conv(pa, pb)
            subtotal = F(0)
            for j in range(a - b, a + b + 1, 2):
                outer = conv(minus(a + b + 1 - j), p)
                inner = conv(minus(a + b + 2 + j), p)
                z = triangle(outer, a + b - 1 + j, inner, a + b - 2 - j)
                require(z > 0, "radial Coulomb coefficient")
                subtotal += 2 * z * ang(a, b, j)
            exchange += 2 * weight * subtotal
            # The two spin traces in the direct term give 4 rather than 2.
            for r, t, pr, pt in ((a, b, pa, pb), (b, a, pb, pa)):
                outer = conv(minus(2 * r + 1), conv(pr, pr))
                inner = conv(minus(2 * t + 2), conv(pt, pt))
                direct += 4 * weight * triangle(outer, 2 * r - 1, inner, 2 * t - 2)
    exchange /= radius
    direct /= radius
    gap = exchange / 8
    uniform_gap = (direct - exchange) / (8 * (2 * d - 1))
    saving = gap - uniform_gap
    require(0 < uniform_gap < gap, "successive-minimum ordering")
    require(saving == (2 * d * exchange - direct) / (8 * (2 * d - 1)),
            "same-matrix subtraction")
    with localcontext() as ctx:
        ctx.prec = 42
        z = Decimal(Z)
        denom = z * z.ln()

        def dec(v):
            return Decimal(v.numerator) / Decimal(v.denominator)

        return [m, Z, core, 2 * d, str(radius), str(exchange), str(direct),
                str(gap), str(uniform_gap), str(saving),
                f"{dec(gap)/denom:.12f}", f"{dec(uniform_gap)/z:.12f}",
                f"{dec(saving)/denom:.12f}"]


def main():
    out = Path(__file__).resolve().parent / "resonance.csv"
    tests = (2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24)
    occupation_checks()
    print("Exact one- and two-site occupation probabilities verified for d=3,8.")
    checks = angular_checks(max(tests) - 1)
    print(f"Legendre product identities verified using {checks} angular coefficients.")
    rows = []
    print(" m      Z     core    zero   gap/(Z log Z)   uniform/Z        saving/(Z log Z)")
    for m in tests:
        row = compute(m)
        rows.append(row)
        print(f"{m:2d} {row[1]:6d} {row[2]:8d} {row[3]:7d}   "
              + "   ".join(row[-3:]), flush=True)
    with out.open("w", encoding="ascii", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["m", "Z", "rank_P", "rank_M", "R", "I_M", "D_M",
                    "gap", "uniform_gap", "repulsion_saving",
                    "gap_over_Z_log_Z", "uniform_gap_over_Z",
                    "saving_over_Z_log_Z"])
        w.writerows(rows)
    print("Exact radial equations, positivity, level counts and energy differences verified.")
    print("Normalization uses the natural logarithm. Rational data are in resonance.csv.")


if __name__ == "__main__":
    main()
