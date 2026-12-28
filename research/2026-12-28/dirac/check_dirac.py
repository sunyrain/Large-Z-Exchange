"""Reproduce finite checks for the nonradial Hartree-Dirac supplement.

Python 3.10+ with the standard library. No downloads. All variational and
pair comparisons here use the same four spatial orbitals with two spins.
The finite model keeps an entire angular representation. It has no
continuum at infinity and does not test the large-Z limit numerically.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
from math import cos, fsum, pi, sin, sqrt
from pathlib import Path


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def close(actual, target, tol=2e-11):
    require(abs(actual-target) <= tol*max(1.0, abs(target)),
            f"{actual} differs from {target} beyond {tol}")


def power_checks():
    k = Q(5, 2)
    h = Q(1, 3)
    d = Q(5, 27)
    cap = Q(1, 6)
    B = (5-k)*h
    require(B == (7-k)*d == Q(5, 6), "weighted scale")
    umax = Q(1, 20)+k+k*k
    require(umax/Q(119, 10) < Q(3, 4), "t upper bound")
    require(Q(1, 4)**2 > Q(3, 8)**3, "radial compensation")
    require((1+k)/8 == Q(7, 8)/2, "radial Hardy cost")
    angular = 2+(1-k*k)/4
    require(angular == Q(11, 16), "mean-zero angular gap")
    require(Q(2, 3)+Q(1, 18) < Q(7, 9), "L1 logarithmic margin")
    require(Q(1, 3)+Q(4, 9) == Q(7, 9), "L1 positive band")
    require((Q(7, 9)+Q(7, 3))*Q(3, 8)+Q(5, 12) == Q(19, 12),
            "energy variation of the Dirac term")
    require(B+h*(k-2) == 1, "angular sum")
    require(Q(1, 7) < d, "first pointwise comparison")
    field = Q(2, 5)*(1-2*d)
    require(field == Q(34, 135) < Q(3, 10), "refined pointwise field")
    require(4*d == Q(20, 27) < Q(3, 4), "chemical shift")
    require(2*(4*d-1)+3*(h-d) == -Q(2, 27), "outer shell shift")
    require(k*d-2*cap == Q(7, 54) < (k-2)*h, "capped moment")
    require(5*d == Q(25, 27) < 1, "occupied exterior")
    require((h-1)*Q(5, 4)+Q(2, 3) == -Q(1, 6), "nuclear count")
    require(Q(1, 4)/5 == Q(1, 20), "inner crossing")
    require((3-k)/24 == Q(1, 48) > Q(1, 100), "last loss")
    # Absolute density comparison, exponents measured per theta.
    require(Q(2, 5)/4 == Q(1, 2)-Q(2, 5) == Q(1, 10),
            "inner trace crossing")
    require(Q(1, 4)-Q(1, 7) == Q(3, 4)/7 == Q(3, 28),
            "outer L1 matching")
    require(Q(1, 2)-Q(3, 7) == Q(1, 14), "outer Taylor matching")
    require(Q(1, 14)/2 > Q(1, 40), "classical derivative margin")
    require(Q(2, 3)+(h-d)/2-(k-2)*d == Q(35, 54),
            "localization gradient, low bands")
    require(Q(1, 3)+4*(h-d)-(k-2)*d == B,
            "localization gradient, positive bands")
    require(Q(1, 3)+7*d/2 == Q(53, 54) < 1-Q(1, 12)/14,
            "exterior density remainder")
    print("exact: L1 matching 3/28, Taylor matching 1/14 per theta.")
    print(f"exact: weighted exponent {B}, angular gap {angular}, "
          f"field ratio exponent {field}")
    print(f"exact: shift {4*d}, exterior cost {5*d}, cap ratio {k*d-2*cap}")


def finite_certificates():
    # 3 < pi < 4 and w=1/100 suffice.  K2 is the l=2 Slater integral.
    w = Q(1, 100)
    K2_min, K2_max = 4/(2+w)**3, Q(1, 2)
    I_low, I_high = Q(1), Q(2)
    cx_low, cx_high = Q(2, 3), Q(1)
    require(4*4*(2+w)**2*w < 1, "Ip > 1 by Jensen")
    require(2/(4*3*4*w) < I_high**3, "Ip < 2")
    require(Q(3, 4)**3*Q(3, 4) > cx_low**3, "cx lower bound")
    require(Q(1, 50)*I_high/3 < K2_min/10, "uniform minimizer")
    # 3^(-2/3) > 4/9.
    require(Q(4, 9)**3*9 < 1, "lower bound on 3^(-2/3)")
    require(Q(4, 9)*cx_low*I_low*Q(4, 9) > K2_max/5,
            "strict concavity at Dirac coefficient")
    # Increasing the core occupation while reducing the entire p matrix
    # proportionally strictly lowers the energy when the core is not full.
    cost_bound = (8-9/(2*w*w)+Q(3, 2) + 16 + Q(3, 2)
                  + Q(4, 3)*cx_high*I_high*2)
    require(cost_bound < -44000, "core charge derivative")
    print(f"exact: both finite minimizers certified, "
          f"core derivative <= {float(cost_bound):.1f}")


def gauss(n):
    """Gauss-Legendre nodes and weights on [0,1] for an even order."""
    require(n % 2 == 0 and n >= 8, "even order >= 8 required")

    def pair(x):
        a, b = 1., x
        for k in range(2, n+1):
            a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
        return b, n*(x*b-a)/(x*x-1.)

    rule = []
    for j in range(1, n//2+1):
        x = cos(pi*(j-.25)/(n+.5))
        for _ in range(25):
            p, dp = pair(x)
            step = p/dp
            x -= step
            if abs(step) < 3e-16:
                break
        p, dp = pair(x)
        weight = 1/((1-x*x)*dp*dp)
        rule.extend([((1-x)/2, weight), ((1+x)/2, weight)])
    rule.sort()
    for k in (0, 1, 8, 14):
        close(fsum(w*x**k for x, w in rule), 1/(k+1), 2e-14)
    return rule


def radial(rule, start, width, ell_values):
    """Use t=(r-start)/width. The normalized radial probability is p(t)dt."""
    def r(t):
        return start+width*t

    def p(t):
        return 2*sin(pi*t)**2

    def avg(fn):
        return fsum(w*p(x)*fn(r(x)) for x, w in rule)

    close(avg(lambda _: 1), 1)
    nuc = avg(lambda x: 1/x)
    kinetic = pi*pi/(2*width*width)
    if start:
        kinetic += avg(lambda x: 1/(x*x))

    # Cube the distance to either endpoint before the fractional power.
    def local(t):
        return p(t)*(p(t)/(4*pi*width*r(t)**2))**(1/3)

    lda = fsum(w*1.5*x*x*(local(x**3/2)+local(1-x**3/2))
               for x, w in rule)
    # Integrate strictly below the radial diagonal and double.
    slater = {}
    for ell in ell_values:
        slater[ell] = 2*fsum(
            u*x*p(x)*fsum(v*p(x*y)*(r(x*y)/r(x))**ell/r(x)
                           for y, v in rule)
            for x, u in rule)
    return kinetic-3*nuc, nuc, lda, slater


def angular(rule, count):
    """Angular averages, relative to the occupied p-axis at count=1."""
    # z=abs(cos theta)=x^3 removes the fractional power at the equator.
    data = []
    for x, w in rule:
        z = x**3
        s = sqrt(max(0., 1-z*z))
        for j in range(8):
            ang = 2*pi*j/8
            u = (z, s*cos(ang), s*sin(ang))
            f = 3*fsum(t*t for t in u[:count])/count
            data.append((3*x*x*w/8, u, f))

    def avg(fn):
        return fsum(w*fn(u, f) for w, u, f in data)

    close(avg(lambda u, f: f), 1.)
    var = avg(lambda u, f: (f-1)**2)
    power = avg(lambda u, f: f**(4/3))
    root = avg(lambda u, f: f**(1/3))
    close(var, .8 if count == 1 else 0.)
    close(power, 3**(7/3)/11 if count == 1 else 1.)
    close(root, 3**(4/3)/5 if count == 1 else 1.)
    if count == 3:
        # Exact spherical identities, after the independent angular checks.
        var, power, root = 0., 1., 1.
    quad = [[avg(lambda u, f: (3*u[i]*u[j]-(i == j))**2)
             for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            close(quad[i][j], .8 if i == j else .6)
    hartree = [avg(lambda u, f: (f-1)*3*u[i]**2) for i in range(3)]
    local = [avg(lambda u, f: f**(1/3)*3*u[i]**2) for i in range(3)]
    return var, power, root, quad, hartree, local


def finite(order):
    rule = gauss(order)
    ec, _, ic, jc = radial(rule, 0., 1., [0])
    ep, jcp, ip, jp = radial(rule, 2., .01, [0, 2])
    jcore, j0, j2 = jc[0], jp[0], jp[2]
    require(1 < ip < 2 and 4/2.01**3 <= j2 <= .5, "radial inequalities")
    rows = []
    for case, c, count in (("uniform", 1/50, 3),
                           ("axial", .75*(3/pi)**(1/3), 1)):
        var, power, root, quad, hartree, local = angular(rule, count)
        ac = 4*c/3
        d_perp = j2*var/5
        cov = ac*ip*(power-root)
        signed_margin = cov-d_perp
        require(signed_margin >= -1e-12, "rotation inequality")
        eps_s = ec+2*jcore+jcp-ac*ic*2**(1/3)
        eps_p = [ep+2*jcp+j0+j2*hartree[i]/5-ac*ip*local[i]
                 for i in range(3)]
        ef = eps_p[0]
        require(eps_s < ef and ef > 0., "finite filling")
        for ei in eps_p[:count]:
            close(ei, ef)
        if count == 1:
            require(eps_p[1] > ef+1e-3, "axial splitting")
            close(eps_p[1], eps_p[2])
            close(signed_margin, 2*(eps_p[1]-ef)/3, 3e-11)

        # M contains 2*count states.  Occupy one of them uniformly.
        p = 1/(2*count)
        # The ball Gram matrix of products of spatial orbitals.
        gram = [[(j0 if i == j else 0.)+j2*quad[i][j]/5
                 for j in range(count)] for i in range(count)]
        second = 2*p*fsum(sum(row) for row in gram)
        close(second, j0+(4+3*(count-1))*j2/25)
        dp = j0+d_perp
        q = (1-p)*second
        fluct = second-dp
        i_eta = p*second
        direct = 4*jcore+4*jcp+dp
        i_gamma = 2*jcore+i_eta
        repulsion = jcore+2*jcp
        pair_diff = direct-i_gamma-2*repulsion
        close(pair_diff, q-fluct)
        require(q > 0 and fluct >= -1e-12 and pair_diff > 0, "pair signs")
        if count == 1:
            close(fluct, 0)
            fluct = 0.
        else:
            require(fluct > 0, "nonzero counting variance")
        rows.append(dict(order=order, case=case, c_D=c, spatial_count=count,
                         J0=j0, J2=j2, Ip=ip, Jcore=jcore, Jcross=jcp,
                         nonradial_D=d_perp, rotation_rhs=cov,
                         linear_margin=signed_margin, p_fermi=ef,
                         angular_split=eps_p[1]-ef, q=q, variance=fluct,
                         pair_difference=pair_diff, direct=direct,
                         I_gamma=i_gamma, repulsion=repulsion))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("dirac.csv"),
                        help="CSV file to create or replace")
    args = parser.parse_args()
    power_checks()
    finite_certificates()
    data = [row for order in (24, 48, 96) for row in finite(order)]
    for lo, hi in zip(data[2:4], data[4:6]):
        for k in hi:
            if isinstance(hi[k], float):
                close(lo[k], hi[k], 5e-10)
    with args.output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: (format(v, ".11g") if isinstance(v, float) else v)
                         for k, v in row.items()} for row in data)
    for row in data[-2:]:
        print("{case}: Dperp={nonradial_D:.8f}, rot={rotation_rhs:.8f}, "
              "q={q:.8f}, variance={variance:.8f}, "
              "difference={pair_difference:.8f}".format(**row))
        print("finite p Fermi energy={p_fermi:.6f}, "
              "angular split={angular_split:.8f}".format(**row))
    print("48 vs 96: each scalar agrees within 5e-10 * max(1, abs(value)).")
    print("Finite rotationally invariant model only. No continuum fit.")


if __name__ == "__main__":
    main()
