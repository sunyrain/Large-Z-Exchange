"""Independent checks for the transition between atomic nodal axes and planes.

Python 3.10+, standard library. All enclosures use integer or rational
arithmetic. Decimal strings are rounded outwards by integer division.
"""

from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt
from pathlib import Path
from csv import writer


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def atan_bounds(x, pairs=15):
    low = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(2*pairs))
    return low, low+x**(4*pairs+1)/(4*pairs+1)


def pi_bounds():
    lo, hi = atan_bounds(Q(1,5))
    a, b = atan_bounds(Q(1,239))
    return 16*lo-4*b, 16*hi-4*a


def sqrt_bounds(x, bits=155):
    scale = 1 << bits
    a = isqrt(x.numerator*scale**2//x.denominator)
    return Q(a, scale), Q(a+1, scale)


def decimal_bound(x, upper=False, digits=14):
    scale = 10**digits
    value = x.numerator*scale
    floor = value//x.denominator
    if upper and value % x.denominator:
        floor += 1
    return f"{floor//scale}.{floor%scale:0{digits}d}"


def power_two_minus(lo, hi):
    # log 2 = 2 atanh(1/3), then the alternating series of exp(-x).
    n, t = 36, Q(1,3)
    log_lo = 2*sum(t**(2*j+1)/(2*j+1) for j in range(n))
    log_hi = log_lo + 2*t**(2*n+1)/((2*n+1)*(1-t*t))
    x_lo, x_hi = lo*log_lo, hi*log_hi
    require(0 <= x_lo <= x_hi < 1, "Exponential outside the test interval")
    return (sum((-x_hi)**j/factorial(j) for j in range(26)),
            sum((-x_lo)**j/factorial(j) for j in range(27)))


def angular_bounds(m):
    # a = 4^(-m), s = 0, b = 1-a. The Rayleigh bounds apply to psi.
    a = Q(1, 4**m)
    d_lo, d_hi = sqrt_bounds(a*(1-a))
    p_lo, p_hi = pi_bounds()
    lam_lo = 8*d_lo/(p_hi*p_hi)
    lam_hi = 8*d_hi/(p_lo*p_lo*(1-2*d_hi))
    g_lo = (sqrt_bounds(1+lam_lo)[0]-1)*2**m
    g_hi = (sqrt_bounds(1+lam_hi)[1]-1)*2**m
    low, high = power_two_minus(g_lo, g_hi)
    return a, g_lo, g_hi, low, high


def angular_table():
    p_lo, p_hi = pi_bounds()
    c_lo, c_hi = 4/p_hi**2, 4/p_lo**2
    t_lo, t_hi = power_two_minus(c_lo, c_hi)
    rows = []
    for m in [3, 4, 6, 8, 10, 12, 16, 20, 24, 28, 32]:
        a, gl, gu, tl, tu = angular_bounds(m)
        require(0 < gl < c_lo < c_hi < gu, "Angular check")
        require(0 < tl < t_lo < t_hi < tu < 1, "Attenuation check")
        rows.append([m, a, decimal_bound(gl), decimal_bound(gu, True),
                     decimal_bound(tl), decimal_bound(tu, True)])
    rows.append(["limit", "0", decimal_bound(c_lo), decimal_bound(c_hi, True),
                 decimal_bound(t_lo), decimal_bound(t_hi, True)])
    return rows


def weak_aspect_lower(aspect, cells=48, samples=8192):
    # I_l(e), with e=l^3/60^4. Split tan(phi) at one, then use t and 1/t.
    # On each interval of t the two resulting arguments of I are monotone.
    p_lo, p_hi = pi_bounds()
    e = aspect**3/Q(60**4)
    scale, n = 1 << 30, 2*samples
    base = [(i**4*scale**2, i**3*n) for i in range(1,n,2)]
    step = n**4*scale**2

    def sample_products(arg):
        den = arg.denominator
        extra = arg.numerator*step
        data = []
        for a, b in base:
            k = min(scale, isqrt((a*den+extra)//(b*den)))
            l = min(scale, k+1)
            data.append(min(k*(scale-k), l*(scale-l)))
        return data

    def branches(j):
        t2 = Q(j,cells)**2
        return [sample_products(e*((1+t2)/b)**3)
                for b in [1+aspect*t2, aspect+t2]]

    left = branches(0)
    total = Q(0)
    for j in range(1, cells+1):
        right = branches(j)
        integrand = Q(0)
        for a, b in zip(left, right):
            sample_sum = sum(isqrt(min(i,k)) for i,k in zip(a, b))
            integrand += Q(sample_sum-scale, n*scale)-p_hi/16
        # Lower bound of the signed integrand divided by 1+t^2.
        t = Q(j if integrand > 0 else j-1, cells)
        total += integrand/(1+t*t)/cells
        left = right
    require(total > 0, "Quadrature lower bound is inconclusive")
    return 1+32*total/(p_hi*p_hi)


def hessian_check(p, delta, x, h, v, l):
    # Compare a coefficient from two binomial expansions with the Hessian
    # quadratic form divided by E0. Increment X in direction h and v by l.
    r2 = delta**2+x[0]**2+x[1]**2
    xx = (x[0]*h[0]+x[1]*h[1])/r2
    h2 = (h[0]**2+h[1]**2)/r2
    yy = l/v
    a, b = Q(p,2), 2-p
    direct = 2*(a*h2 + a*(a-1)*(2*xx)**2/2
                + (2*a*xx)*(b*yy) + b*(b-1)*yy**2/2)
    cross = p*(p-2)
    formula = (p*(h2-xx*xx) + p*(p-1)*xx*xx
               -2*cross*xx*yy + (p-2)*(p-1)*yy*yy)
    require(direct == formula and direct > 0, "Hessian mismatch")
    require(p*(p-1)**2*(p-2)-cross**2 == p*(p-2), "Determinant")


def barrier_check(dim, j, r, u, drift, eta):
    # Cartesian powers r^alpha |x_perp|^beta with |x_perp|=ru.
    p = Q(1,3)
    alpha, beta = (1-j)*p, -p
    lap = ((alpha*(alpha+1)+2*alpha*beta)/r**2
           + beta*(beta+dim-2)/(r*u)**2)
    first = (alpha+beta)*drift/r+2*eta*beta*(u**(-2)-1)/r**2
    lead = 2*eta+dim-2-p
    expected = -p*(lead/u**2+j-1-2*eta-p*(j*j-1)+j*r*drift)/r**2
    require(lap + first == expected, "Angular barrier derivative")


def main():
    rows = angular_table()
    checks = []
    for l, target in [(Q(1,4), Q("1.0013")), (Q(1,16), Q("1.0007"))]:
        lower = weak_aspect_lower(l)
        require(lower**2 > target**3, "Weak-aspect certificate")
        checks.append(f"I_l(l^3/60^4)/I(0) > {decimal_bound(lower)} at l={l}")
        checks.append(f"K({l}) > {decimal_bound(target, digits=4)}")
    count_h = count_b = 0
    for args in product([6, 8, 12, 18, 32], [Q(1,3), Q(1,27), Q(1,729)],
                        [(Q(0), Q(0)), (Q(1,9), Q(-1,19)), (Q(2), Q(-3))],
                        [(Q(1), Q(-1)), (Q(3,7), Q(9,2))],
                        [Q(1,4), Q(2,3), Q(7,8)], [Q(-1,2), Q(1), Q(5,9)]):
        hessian_check(*args)
        count_h += 1
    for args in product([1,2], [0,4,8], [Q(20), Q(1000), Q(10**7)],
                        [3*Q(1,5), Q(1,4), Q(1,10**5)],
                        [Q(-1), Q(-7,6), Q(-2,3)], [Q(7,8), Q(19,20), Q(1)]):
        barrier_check(*args)
        count_b += 1

    with Path("transition.csv").open("w", encoding="utf-8", newline="") as file:
        table = writer(file, lineterminator="\n")
        table.writerow(["m", "a", "gamma_over_sqrt_a_lower", "gamma_over_sqrt_a_upper",
                        "attenuation_lower", "attenuation_upper"])
        table.writerows(rows)
    summary = [
        "Integer and rational enclosures passed",
        f"Angular brackets for a=4^(-m) at {len(rows)-1} positive parameters",
        f"4/pi^2 in ({rows[-1][2]}, {rows[-1][3]})",
        f"2^(-4/pi^2) in ({rows[-1][4]}, {rows[-1][5]})",
        *checks,
        f"Exact compensation Hessians = {count_h}",
        f"Exact angular barrier derivatives = {count_b}",
        "No fitted ion parameters. The angular attenuation test concerns the homogeneous equation."
    ]
    report = "\n".join(summary)+"\n"
    Path("transition.log").write_bytes(report.encode("utf-8"))
    print(report, end="")


if __name__ == "__main__":
    main()
