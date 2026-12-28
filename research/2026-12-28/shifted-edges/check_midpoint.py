"""Check the half-integer endpoint by high-precision interpolation.

No kernel of a physical atom enters this test. Uses mpmath only, and takes
no input other than the optional supplied CSV in default mode.
"""
from __future__ import annotations
import argparse
import csv
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
TABLE = HERE / "midpoint.csv"
ORDERS = (20, 34)
SHELLS = (4, 8, 16, 32, 64, 128, 256)


def density(h, n, t):
    """h^3 rho at E(n), allowing continuous n. Observation radius r=1."""
    def ab(w):
        z = w/(h*h*n)
        ex = mp.exp(-z/2)
        f = mp.hyp1f1(1-n, 2, z)
        return w*ex*f, ex*((1-z/2)*f + z*(1-n)/2*mp.hyp1f1(2-n, 3, z))
    if t == 0:
        a,b = ab(2)
        return (b*b + (mp.mpf('.5') - 1/(4*h*h*n*n))*a*a/(h*h))/(mp.pi*h)
    a,b = ab(2-t)
    c,d = ab(2+t)
    return (b*c-a*d)/(2*mp.pi*h*t)


def evaluate(N, order):
    center = N + mp.mpf('.5')
    h = (1/(2*center**2))**mp.mpf('.375')
    theta = 1/(2*h*h*center**2)
    # x = -E/theta = (center/n)^2. Integrate the interpolating polynomial
    # by continuous moments and by the exact discrete Hurwitz moments.
    moments = [2*theta*center**(2*k+2)*mp.zeta(2*k+3,N+1) for k in range(order)]
    rows = []
    for chart, t in [('diagonal', mp.mpf('0')), ('one_h', h), ('fixed', mp.mpf('.5'))]:
        coeff = mp.chebyfit(lambda x: density(h,center/mp.sqrt(x),t), [0,1], order)
        coeff = list(reversed(coeff))
        discrete = mp.fsum(c*mu for c,mu in zip(coeff, moments))
        integral = mp.fsum(c*theta/(j+1) for j,c in enumerate(coeff))
        if order == ORDERS[1]:
            # Independently check the first few terms of the infinite tail.
            for n in range(N+1, N+6):
                assert abs(mp.polyval(list(reversed(coeff)), (center/n)**2)
                           - density(h, mp.mpf(n), t)) < mp.mpf("1e-29")
        # Integral cut at the last occupied integer instead of N+1/2.
        last = mp.fsum(c*theta*(center/N)**(2*(j+1))/(j+1)
                       for j,c in enumerate(coeff))
        midpoint_error = discrete-integral
        last_error = discrete-last
        first = mp.diff(lambda q: density(h,q,t)/(h*h*q**3),center)/24
        rows.append((N,chart,h,theta,discrete,integral,midpoint_error,last_error,
                     midpoint_error/(h*h*theta**2),first,midpoint_error-first))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true", help="regenerate the CSV")
    args = parser.parse_args()
    mp.mp.dps = 80
    rows = []
    print("Midpoint versus last occupied integer, theta=h^(2/3), 80 decimal digits.")
    print("N     diagonal_error      last_endpoint      max_scaled         max_refinement")
    for n in SHELLS:
        low = evaluate(n, ORDERS[0])
        high = evaluate(n, ORDERS[1])
        local = []
        for a,b in zip(low,high):
            gap = max(abs(a[j]-b[j]) for j in (4,5,6))
            assert gap < mp.mpf("2e-18")
            assert abs(a[7]-b[7]) < mp.mpf("1e-15")
            assert abs(b[8]) < mp.mpf(".04")
            assert abs(b[6]) < abs(b[7])
            assert abs(b[-1]) < mp.mpf(".1")*abs(b[6])
            row = (*b, gap)
            local.append(row)
            rows.append(row)
        print(f"{n:<4d}  {float(local[0][6]):.8e}   {float(local[0][7]):.8e}   "
              f"{max(float(abs(u[8])) for u in local):.8e}     "
              f"{max(float(abs(u[-1])) for u in local):.6e}")
    names=["N","chart","h","theta","discrete_tail","midpoint_integral",
           "midpoint_error","last_integer_error","scaled_error","first_correction",
           "after_first","refinement"]
    if args.write:
        with TABLE.open("w",newline="",encoding="utf-8") as fp:
            writer=csv.writer(fp,lineterminator="\n")
            writer.writerow(names)
            for row in rows:
                writer.writerow([*row[:2],*(mp.nstr(x, 30) for x in row[2:])])
        print("Wrote midpoint.csv.")
    else:
        with TABLE.open(encoding="utf-8",newline="") as fp:
            reader=csv.reader(fp)
            assert next(reader)==names
            data=list(reader)
        assert len(data)==len(rows)
        for a,b in zip(data,rows):
            assert int(a[0])==b[0] and a[1]==b[1] and len(a)==len(b)
            for expected,actual in zip(a[2:],b[2:]):
                assert abs(mp.mpf(expected)-actual)<mp.mpf('1e-26')
        print(f"Checked all {len(rows)} entries of midpoint.csv.")
    print("PASS. The interpolation check is finite precision, not an interval proof.")


if __name__=="__main__":
    main()
