"""Rational bounds for the hydrogen calibration of the three exchange factors.

No floating point operation enters a bound or sign decision. For the derivation
see CALIBRATION.md. This independent script uses only the Python standard library.
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm
from pathlib import Path

K = Q(804, 1000)
GOAL = Q(5, 16)
MODELS = {
    "LZ17-H": (Q(17, 81), "1.0683924620", "1.0683924621"),
    "PBE-H": (Q("0.2195149727645171"), "0.8204255700", "0.8204255701"),
    "GE2-H": (Q(10, 81), "7.9424740035", "7.9424740036"),
}
DEGREE = 80
SCALE = 10**140
HERE = Path(__file__).resolve().parent


def constants():
    def atan(q):
        n = 112  # alternating series, a lower bound after an even number of terms
        lo = sum(Q((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n))
        return lo, lo+Q(1, (2*n+1)*q**(2*n+1))
    a0, a1 = atan(5)
    b0, b1 = atan(239)
    pi0, pi1 = 16*a0-4*b1, 16*a1-4*b0
    assert 3 < pi0 < pi1 < 4
    n = 166
    lo = sum(Q(2, (2*k+1)*3**(2*k+1)) for k in range(n))
    hi = lo+Q(2, (2*n+1)*3**(2*n+1))*Q(9, 8)
    assert int(lo*SCALE) == int(hi*SCALE)
    return pi0, pi1, int(lo*SCALE)


PI0, PI1, LOG = constants()


def cube(x):
    """Outward rational enclosure of the positive cube root of x."""
    s = 10**24
    lo, hi = 0, s
    assert 0 < x < 1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3*x.denominator <= x.numerator*s**3:
            lo = mid
        else:
            hi = mid
    assert Q(lo, s)**3 <= x < Q(hi, s)**3
    return Q(lo, s), Q(hi, s)


def prefactors(mu):
    lda = lambda p: Q(81, 512)**3*48/p**2
    c = lambda p: (mu/K)**3/(36*p**2)
    return (cube(lda(PI1))[0], cube(lda(PI0))[1]), (cube(c(PI1))[0], cube(c(PI0))[1])


def endpoint(n, j, half, ell):
    """The primitive at v=1 or v=1/2 using log(2) = ell/SCALE."""
    t = (j+half)*ell
    num = (n*t)**2 + 2*n*t*SCALE + 2*SCALE**2
    den = n**3*SCALE*(2**(n*half))
    return num//den, -((-num)//den)


@lru_cache(maxsize=None)
def moment(n, j, tail):
    """Bounds, in units of 1/SCALE, on the v^(n-1) log²(v/2^j) moment."""
    lo = endpoint(n, j, 0, LOG)[0]
    hi = endpoint(n, j, 0, LOG+1)[1]
    if not tail:
        lo -= endpoint(n, j, 1, LOG+1)[1]
        hi -= endpoint(n, j, 1, LOG)[0]
    return lo, hi


def polynomial(r, degree):
    """Exact coefficients of 1 + r + ... + r^degree over a common denominator."""
    den = lcm(*(x.denominator for x in r))
    a, b, c = (int(x*den) for x in r)
    p, q = [1], 1
    for _ in range(degree):
        t = [0]*(len(p)+2)
        for i, x in enumerate(p):
            t[i] += x*a
            t[i+1] += x*b
            t[i+2] += x*c
        q *= den
        t[0] += q
        p = t
    return p, q


def integral(c, b):
    """Bound I, the expectation of 1/(1+t+b t²)."""
    total_lo, total_hi, rho = Q(0), Q(0), Q(0)
    for j in range(7):
        tail = j == 6
        d = c*2**j
        a = 0 if tail else Q(1, 2)
        small = a*a+d*a+b*d*d
        large = 1+d+b*d*d
        center = (large+small)/2
        rho = max(rho, (large-small)/(large+small))
        p, q = polynomial([1-b*d*d/center, -d/center, -1/center], DEGREE)
        lo, hi = 0, 0
        for i, coef in enumerate(p):
            m, n = moment(i+4, j, tail)
            lo += coef*(m if coef >= 0 else n)
            hi += coef*(n if coef >= 0 else m)
        prefactor = Q(4, q*SCALE*4**j)/center
        total_lo += lo*prefactor
        total_hi += hi*prefactor
    # Pointwise remainder <= rho^(N+1) since v²/D <= 1. Total mass equals one.
    assert 0 < rho <= Q(3, 5)
    err = Q(3, 5)**(DEGREE+1)
    assert total_lo <= total_hi and total_hi-total_lo < Q(1, 10**50)
    return total_lo-err, total_hi+err


def magnitude(mu, b):
    (l0, l1), (c0, c1) = prefactors(mu)
    # I decreases with c. Positive local and enhancement factors permit
    # independent bounds even though both prefactors involve pi.
    i0 = integral(c1, b)[0]
    i1 = integral(c0, b)[1]
    assert 0 < i0 <= i1 < 1
    return l0*(1+K*(1-i1)), l1*(1+K*(1-i0))


def certificate():
    rows = []
    for name, (mu, low, high) in MODELS.items():
        for b, side in ((low, "below"), (high, "above")):
            a, z = magnitude(mu, Q(b))
            lower = ((a-GOAL)*10**18).__floor__()
            upper = ((z-GOAL)*10**18).__ceil__()
            if not (lower <= upper and (upper < 0 if side == "below" else 0 < lower)):
                raise ArithmeticError((name, b, lower, upper))
            rows.append(dict(model=name, mu=str(mu), b=b, side=side,
                             lower_attohartree=lower, upper_attohartree=upper))
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    rows = certificate()
    path = HERE/"hydrogen_bounds.csv"
    if args.write:
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    with path.open(encoding="utf-8") as f:
        stored = list(csv.DictReader(f))
    assert stored == [{k: str(v) for k, v in r.items()} for r in rows]
    for r in rows:
        print(*r.values())
