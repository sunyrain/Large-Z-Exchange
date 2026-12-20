"""Independent finite identities and transfer cut tests for Jump-Pressure.tex."""
from fractions import Fraction as Q
import mpmath as mp
import sympy as sp


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def test_division():
    # Exact complex divided differences for a single occupied/empty pair,
    # using the derivative of a rotating projector for its scalar response.
    count = 0
    i = sp.I
    for a in range(1, 7):
        for b in range(1, 8):
            for sign in (-1, 1):
                En = sp.diag(-a, b)
                Occ = sp.diag(1, 0)
                A = sp.diag(3*a-2, b-4)
                W = sp.Matrix([[2, a+i*b], [a-i*b, -1]])
                D = sp.Matrix([[1, b+i*sign], [b-i*sign, 3]])
                X = (A*W+W*A)/2
                X[0, 0] = X[1, 1] = 0
                B = sp.Matrix([[0, -X[0, 1]/(a+b)], [X[1, 0]/(a+b), 0]])
                Y = sp.Matrix([[0, -D[0, 1]/(a+b)], [-D[1, 0]/(a+b), 0]])
                check((En*B-B*En-X).applyfunc(sp.expand) == sp.zeros(2), "division")
                check((En*Y-Y*En+D*Occ-Occ*D).applyfunc(sp.expand) == sp.zeros(2),
                      "projector derivative")
                check(sp.expand((Y*X).trace()+(D*(B*Occ-Occ*B)).trace()) == 0,
                      "pressure sign")
                count += 1
    return count


def test_intervals():
    # Rational squared inequalities avoid squaring the upper root
    # without first checking the ordering.
    count = 0
    for j in range(1, 26):
        p = Q(2*j+1, j+1)
        for k in range(1, 15):
            q = Q(k, 15)
            gap = (p*p-q*q)/2
            for K in (Q(1, 50),p-q,(p-q)*Q(9, 10),p,p+q,
                      (p+q)*Q(11, 10),Q(10)):
                u = gap/K-K/2
                length = q*q-u*u
                check((length >= 0) == (p-q <= K <= p+q), "K interval")
                check(4*K*K*length == ((p+q)**2-K*K)*(K*K-(p-q)**2),
                      "transverse kinetic energy")
                count += 1
    return count


def endpoint_speeds():
    mp.mp.dps = 70
    err = mp.mpf(0)
    count = 0
    k = mp.mpf("1.625")
    for x in ("1e-16", "0.1", "0.75", "10", "1e6", "1e18"):
        for y in (mp.mpf("1e-12"), mp.mpf(".17"), k*k/2-mp.mpf("1e-18")):
            x = mp.mpf(x)
            def roots(z):
                p = mp.sqrt(z*z+2*x)
                q = mp.sqrt(z*z-2*y)
                return 2*(x+y)/(p+q), p+q
            L, T = roots(k)
            p, q = mp.sqrt(k*k+2*x), mp.sqrt(k*k-2*y)
            Lp, Tp = -L*k/(p*q), T*k/(p*q)
            for power in (1, 2):
                def value(z):
                    left, right = roots(z)
                    return mp.log(right/left) if power == 1 else 1/left-1/right
                exact = Tp/T**power-Lp/L**power
                rel = abs(mp.diff(value, k)-exact)/(1+abs(exact))
                err = max(err, rel)
                count += 1
    check(err < mp.mpf("1e-46"), "endpoint differentiation")
    return count, mp.nstr(err, 6)


def cut_budget():
    # Integrate min(D,2s)*(1-log D)/D exactly on 0<D<1.
    mp.mp.dps = 55
    peak = mp.mpf(0)
    for n in range(2, 40):
        s = mp.mpf(2)**(-n)
        d = 2*s
        v = mp.log(1/d)
        low = mp.quad(lambda t: 1-mp.log(t), [0,d])
        upper = d*mp.quad(lambda t: 1+t, [0,v])
        check(abs(low+upper-d*(2+2*v+v*v/2)) < mp.mpf("1e-50"), "cut budget")
        peak = max(peak, (low+upper)/(s*(1+mp.log(1/s))**2))
    return 38, mp.nstr(peak, 6)


if __name__ == "__main__":
    print("Exact complex divided differences", test_division())
    print("Rational transfer intervals", test_intervals())
    print("Moving endpoint tests, maximum scaled error", *endpoint_speeds())
    print("Removed-interval majorants and peak quotient", *cut_budget())
