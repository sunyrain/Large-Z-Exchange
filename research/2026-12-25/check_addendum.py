#!/usr/bin/env python3
"""Independent quadrature for Coulomb windows and the Kepler finite part.

Python 3.10+ standard library only. The default is read-only. With --write,
replace the two small reference tables in the directory of this file.
Jiangjie Qiu, 25 December 2026. CC BY 4.0. OpenAI Codex assisted with code.
"""

from __future__ import annotations

import argparse
import csv
import math
from decimal import Decimal as D, localcontext
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ArithmeticError(message)


@lru_cache(None)
def rule(order):
    """Gauss-Legendre nodes on (0,1) and positive weights, held in Decimal."""
    require(order % 2 == 0, "Use an even order")
    with localcontext() as ctx:
        ctx.prec = 56
        nodes = []

        def value_and_slope(x):
            a, b = D(1), x
            for k in range(2, order + 1):
                a, b = b, ((2*k-1)*x*b - (k-1)*a)/k
            return b, order*(a-x*b)/(1-x*x)

        for j in range(order//2):
            x = D(str(math.cos(math.pi*(j+0.75)/(order+0.5))))
            for _ in range(16):
                value, slope = value_and_slope(x)
                dx = value/slope
                x -= dx
                if abs(dx) < D("1e-48"):
                    break
            value, slope = value_and_slope(x)
            require(abs(value) < D("1e-45"), "Legendre root failed")
            w = 1/((1-x*x)*slope*slope)
            nodes.extend([((1-x)/2, w), ((1+x)/2, w)])
        require(abs(sum(w for _, w in nodes)-1) < D("1e-46"), "Legendre mass")
        return tuple(sorted(nodes))


def laguerre(n, alpha, x):
    """Generalized Laguerre polynomial from its three-term recurrence."""
    a, b = 0.0, 1.0
    for k in range(n):
        a, b = b, ((2*k + alpha + 1 - x)*b - (k + alpha)*a)/(k+1)
    return b


def shell(n, z):
    """pi n^3 d_n / Z^3 from a positive sum of ordinary Laguerre squares."""
    x = z*z/(4*n)
    a, b = 0.0, math.exp(-x/2)
    total = 0.0
    for k in range(n):
        total += b*b
        a, b = b, ((2*k+1-x)*b - k*a)/(k+1)
    return total/n


def spherical(n, z):
    """The same density from normalized spherical orbitals, at Z=1."""
    x = z*z/(4*n)
    total = []
    for ell in range(n):
        ratio = math.factorial(n-ell-1)/math.factorial(n+ell)
        orbital = (2/n)**1.5 * math.sqrt(ratio/(2*n))
        orbital *= math.exp(-x/2)*x**ell*laguerre(n-ell-1, 2*ell+1, x)
        total.append(n**3*(2*ell+1)*orbital**2/4)
    return math.fsum(total)


def density_checks():
    errors = []
    for n in (1, 2, 3, 5, 8, 13, 20, 35):
        for j in range(65):
            z = 3.8*n*j/64
            x = z*z/(4*n)
            g = math.exp(-x/2)*laguerre(n, 0, x)
            dg = -z/(2*n)*(math.exp(-x/2)*laguerre(n-1, 1, x) + g/2)
            energy = (1 - z*z/(16*n*n))*g*g + dg*dg
            d = shell(n, z)
            errors.extend((abs(d/spherical(n, z) - 1), abs(d/energy - 1)))
    require(max(errors) < 5e-11, "The three shell identities disagree")
    return max(errors)


def finite_mass(n, upper, X, order):
    lo = math.sqrt(8*X)
    dz = math.sqrt(16*X)-lo
    terms = []
    for node, weight in rule(order):
        z = lo + dz*float(node)
        row = math.fsum(shell(i, z)/i**3 for i in range(n, upper))
        terms.append(float(weight)*dz*z**5*row/64)
    return math.fsum(terms)


def hydrogen_rows():
    """All levels N through 2N-1. No missing infinite tail."""
    mu = 5*(2**3.5-1)/(7*(2**2.5-1))
    rows = []
    for n in (32, 64, 128, 256):
        for theta in (0.0, 0.25, 0.5, 0.75):
            t, upper = n-theta, 2*n
            X = (math.sqrt(2)*t)**(4/3)/2
            mass = finite_mass(n, upper, X, 64)
            fine = finite_mass(n, upper, X, 96)
            gap = abs(fine/mass-1)
            require(gap < 2e-10, "Increase the annular quadrature order")
            factor = ((16*X)**2.5 - (8*X)**2.5)/(160*math.pi)
            exact = fine/factor
            leading = (t**-2 - upper**-2)/2
            edge = ((1-2*theta)*t**-3 - upper**-3)/2
            width = -mu*X*(t**-4 - upper**-4)/16
            error = (exact-leading-edge-width)/leading
            recovered = 2*t**3*(exact-leading-width)+(t/upper)**3
            require(abs(X*error) < 0.3, "Unexpected finite-window residual")
            rows.append({
                "N": str(n), "theta": str(theta), "X": f"{X:.10f}",
                "mass": f"{fine:.10f}", "leading_mass": f"{factor*leading:.10f}",
                "width_mass": f"{factor*width:.10f}", "edge_mass": f"{factor*edge:.10f}",
                "scaled_residual": f"{X*error:.8f}", "recovered_edge": f"{recovered:.8f}",
            })
    return rows


def kepler_integral(e, kind, order):
    """Direct integration in u and y=sqrt(1+m*u+u^2/4). No sphere inversion."""
    points = rule(order)

    def angular(u):
        upper = 1+u/2
        lower = abs(1-u/2)
        if kind == "distance":
            lower = max(lower, e/(2*u))
        width = upper-lower
        a, b = u*u/2-1, u*u/12
        total = D(0)
        for t, w in points:
            yy = (lower+width*t)**2
            total += w*(2*yy+a)/(yy+b)**2
        return width*total/(4*u**4)

    if kind == "parameter":
        breaks = (e, D(2))
        free = 1/(8*e**2)
    else:
        high, low = (1+e).sqrt(), (1-e).sqrt()
        breaks = (e/(1+high), e/(1+low), 1+low, D(2), 1+high)
        free = 1/(2*e**2)

    total = D(0)
    for a, b in zip(breaks[:-1], breaks[1:]):
        while a < b:
            upper = min(b, 2*a)
            total += (upper-a)*sum(w*angular(a+(upper-a)*t) for t, w in points)
            a = upper
    end = breaks[-1]
    total += sum(w*angular(end/t)*end/(t*t) for t, w in points)
    return total-free


def kepler_rows():
    rows = []
    worst = D(0)
    with localcontext() as ctx:
        ctx.prec = 44
        for k in range(2, 9):
            e = D(2)**(-k)
            row = {"epsilon": str(e)}
            for kind, constant, second in (
                ("parameter", D(7)/96, -D(1)/144),
                ("distance", D(1)/16, -D(71)/3840),
            ):
                coarse = kepler_integral(e, kind, 24)
                raw = kepler_integral(e, kind, 40)
                worst = max(worst, abs(raw-coarse))
                gap = raw-constant
                residual = gap-second*e**2
                require(abs(residual) < D("0.02")*e**4, "Unexpected cutoff residual")
                row[kind] = f"{raw:.18f}"
                row[kind+"_second"] = f"{gap/e**2:.14f}"
                row[kind+"_after_second"] = f"{residual:.12E}"
            rows.append(row)
    require(worst < D("1e-17"), "Increase the trajectory quadrature order")
    return rows, worst


def archive(name, rows, write):
    path = HERE/name
    if write:
        with path.open("w", encoding="ascii", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="ascii", newline="") as stream:
        expected = list(csv.DictReader(stream))
    require(len(rows) == len(expected), f"{name} row count")
    for i, (a, b) in enumerate(zip(rows, expected), start=1):
        require(list(a) == list(b), f"{name} columns")
        for key in a:
            if name == "kepler.csv":
                good = D(a[key]) == D(b[key])
            elif key in ("N", "theta"):
                good = a[key] == b[key]
            else:
                good = math.isclose(float(a[key]), float(b[key]), rel_tol=1e-10, abs_tol=5e-8)
            require(good, f"{name}, row {i}, column {key}: recomputed value differs")
    print(f"PASS {name}: {len(rows)} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true",
                        help="replace the reference tables next to the script")
    args = parser.parse_args()
    print(f"Maximum relative discrepancy of shell identities: {density_checks():.3g}")
    h = hydrogen_rows()
    archive("hydrogen.csv", h, args.write)
    print("Maximum scaled hydrogen residual:", max(abs(float(a["scaled_residual"])) for a in h))
    k, gap = kepler_rows()
    archive("kepler.csv", k, args.write)
    print(f"Maximum Kepler quadrature refinement gap: {gap:.3E}")
    print("These are arithmetic checks. Analytic uniformity requires the proofs.")


if __name__ == "__main__":
    main()
