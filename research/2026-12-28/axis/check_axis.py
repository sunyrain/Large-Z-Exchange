"""Exact finite checks for the nodal-axis supplement.

Python 3.10+, standard library. The weak-endpoint enclosure uses integer
square roots and a bounded-variation midpoint rule with a uniform error.
"""

from csv import writer
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def atan_bounds(x, pairs=5):
    low = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(2*pairs))
    return low, low + x**(4*pairs+1)/(4*pairs+1)


def pi_bounds():
    a, b = atan_bounds(Q(1,5))
    c, d = atan_bounds(Q(1,239))
    return 16*a-4*d, 16*b-4*c


def weak_factor(samples=32768, bits=30):
    """Bound [max_e I(e) / I(0)]^(2/3) over the whole half-line."""
    scale, n = 1 << bits, 2*samples
    half = scale//2
    base = [(i**4 * scale**2, n*i**3) for i in range(1, n, 2)]
    step = n**4 * scale**2

    def heights(e):
        # x = i/n, T = sqrt(x + e/x^3). Clamp at 1 before evaluating
        # sqrt(T(1-T)), since its positive-part extension vanishes for T>=1.
        shift = step * e.numerator
        den = e.denominator
        return [min(scale, isqrt((a*den + shift)//(b*den))) for a, b in base]

    def low_fixed(ts):
        total = 0
        for t in ts:
            v = min(scale, t+1)
            total += isqrt(min(t*(scale-t), v*(scale-v)))
        return Q(total-scale, n*scale)

    def high_interval(lo, hi):
        total = 0
        for a, b in zip(lo, hi):
            # Closest point to 1/2 in the enclosing interval.
            t = a if a >= half else min(half, b+1)
            total += 1 + isqrt(t*(scale-t))
        return Q(total+scale, n*scale)

    p_lo, p_hi = pi_bounds()
    base_lo, base_hi = p_lo/16, p_hi/16
    try_at = Q(1, 60**4)
    best_lower = low_fixed(heights(try_at))
    lower_factor, upper_factor = Q(10019, 10000), Q(10021, 10000)
    require(best_lower**2 > lower_factor**3 * base_hi**2, "Raise resolution")
    threshold = upper_factor**3 * base_lo**2
    todo = [(Q(0), Q(1), heights(Q(0)), heights(Q(1)), 0)]
    cells = []
    while todo:
        left, right, h_left, h_right, depth = todo.pop()
        bound = high_interval(h_left, h_right)
        if bound**2 < threshold:
            cells.append((left, right, depth, bound))
            continue
        require(depth < 50 and len(cells) < 5000, "Interval enclosure stalled")
        mid = (left+right)/2
        h_mid = heights(mid)
        todo.append((mid, right, h_mid, h_right, depth+1))
        todo.append((left, mid, h_left, h_mid, depth+1))
    require(cells[0][0] == 0 and cells[-1][1] == 1, "Missing endpoint")
    require(all(i[1] == j[0] for i, j in zip(cells[:-1], cells[1:])),
            "Gap or overlap in the certified partition")
    return cells, best_lower, max(c[3] for c in cells), lower_factor, upper_factor


def circular_constants():
    """Rational enclosures for J, C and their critical coefficients."""
    scale = 1 << 110
    a = isqrt(2*scale**2)
    r_lo, r_hi = Q(a, scale), Q(a+1, scale)
    n = 28

    def series(x):
        return 2*sum(x**(2*i+1)/(2*i+1) for i in range(n))

    # log(1+sqrt(2)) = 2 atanh(sqrt(2)-1).
    x = r_hi-1
    ln_lo = series(r_lo-1)
    ln_hi = series(x)+2*x**(2*n+1)/((2*n+1)*(1-x*x))
    pi_lo, pi_hi = pi_bounds()
    j_lo, j_hi = pi_lo*(7*r_lo+3*ln_lo)/16, pi_hi*(7*r_hi+3*ln_hi)/16
    c_lo, c_hi = 2*j_lo/3, 2*j_hi/3
    checks = [
        ("J", j_lo, j_hi, 1, 1, "2.462933182828", "2.462933182829"),
        ("C", c_lo, c_hi, 1, 1, "1.641955455218", "1.641955455219"),
        ("strong", 5*c_lo/8, 5*c_hi/8, 2, 3, "1.017405916495", "1.017405916496"),
        ("weak", c_lo, c_hi, 2, 3, "1.391791716171", "1.391791716172"),
    ]
    for name, low, high, u, v, lower, upper in checks:
        require(Q(lower)**v < low**u <= high**u < Q(upper)**v,
                "Circular endpoint enclosure failed: " + name)
    return [name+" in ("+lo+", "+hi+")" for name, *_, lo, hi in checks]


def check_axis_profile(a, y1, y2):
    b = 1-a
    profile_mass = 1+a*y1*y1+b*y2*y2
    # Evaluate Delta sqrt(M)/(2 sqrt(M)) from M, its gradient and Laplacian.
    grad_squared = (2*a*y1)**2 + (2*b*y2)**2
    potential = (2*a+2*b)/(4*profile_mass)-grad_squared/(8*profile_mass**2)
    target = (1+a*b*(y1*y1+y2*y2))/(2*profile_mass**2)
    require(potential == target, "Incorrect sign or factor in the axis profile")
    require(0 < target <= Q(1,2), "Unphysical test value")


def check_exponents(d, p):
    m, nu = 3-d, (4*d-3)/Q(8)
    require(nu/3-d/Q(6) == Q(-1,8), "Core radius exponent")
    require(nu/3+m/Q(6) == Q(3,8), "Transverse width exponent")
    require(2*nu/3+m/Q(3) == Q(3,4), "Peak height exponent")
    # Substitution t = tau^8/sigma in the radial integral.
    first, second = (6*p+3-4*d)/8, (2*p-3)/8
    require(first+second == p-d/Q(2), "Beta normalization")
    require(first-p+d/Q(2) == (3-2*p)/8, "Ionic coefficient exponent")


def main():
    cells, lo, hi, k_lo, k_hi = weak_factor()
    circular = circular_constants()
    axis_checks = exponent_checks = 0
    for a, y, z in product([Q(1,1000), Q(1,5), Q(2,7), Q(1,2)],
                            [Q(i,3) for i in range(-7,8)],
                            [Q(j,5) for j in range(-9,10)]):
        check_axis_profile(a, y, z)
        axis_checks += 1
    for d, p in product([1,2], [Q(8,5), Q(2), Q(5,2), Q(3), Q(9)]):
        check_exponents(d, p)
        exponent_checks += 1

    with Path("axis.csv").open("w", encoding="utf-8", newline="") as file:
        output = writer(file, lineterminator="\n")
        output.writerow(["epsilon_left", "epsilon_right", "bisection_depth",
                         "rigorous_upper_bound_for_I"])
        output.writerows(cells)
    summary = [
        "Rational endpoint checks completed",
        "Plane weak factor in ("+str(k_lo)+", "+str(k_hi)+")",
        "Lower bound for I(60^-4) = "+str(lo),
        "Upper bound for sup I = "+str(hi),
        "Certified dyadic cells = "+str(len(cells)),
        "Maximum bisection depth = "+str(max(c[2] for c in cells)),
        "Circular axis in scaled atomic units",
        *circular,
        "Exact axis profile evaluations = "+str(axis_checks),
        "Exact scale and beta substitutions = "+str(exponent_checks),
        "No fitted atomic data and no numerical estimate of kappa_Z.",
    ]
    report = "\n".join(summary)+"\n"
    Path("axis.log").write_bytes(report.encode("utf-8"))
    print(report, end="")


if __name__ == "__main__":
    main()
