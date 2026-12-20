"""Finite diagnostics for Geometry-Response.tex, with one spin throughout."""
from fractions import Fraction as Q
import mpmath as mp
import sympy as sp


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def geometry():
    r, q, rho, k = sp.symbols("r q rho k", positive=True)
    u = (q*q-r*r-rho*rho)/(2*r*rho)
    slope = -u
    change = slope-(r-q)/rho
    check(sp.simplify(change-(rho*rho-(r-q)**2)/(2*r*rho)) == 0,
          "flat derivative correction")
    c = (r*r+q*q-rho*rho)/(2*r*q)
    check(sp.simplify(q*q*(-sp.diff(c, rho))-rho*q/r) == 0, "sphere measure")
    # The shell phase at zero length in geodesic variables.
    v, p, a, b = sp.symbols("v p a b", real=True)
    phase = p/k+v*(k*k-p*p-a*a-b*b)/2
    for sign in (1, -1):
        pt = {v: sign/k**2, p: sign*k, a: 0, b: 0}
        check(phase.subs(pt) == sign, "critical value")
        check(all(sp.simplify(sp.diff(phase, x).subs(pt)) == 0 for x in pt),
              "stationarity")
        check(sp.simplify(sp.hessian(phase, list(pt)).det().subs(pt)+k**-2) == 0,
              "Jacobi shell Hessian")
    return True


def gaussian_test():
    # Untruncated Gaussian momentum profiles give an exact independent
    # plate normalisation and spherical curvature check.
    mp.mp.dps = 50
    pi = mp.pi
    worst = mp.mpf(0)
    scales = []
    count = 0
    for a, b in ((mp.mpf(".75"), mp.mpf("2")), (mp.mpf("1.5"), mp.mpf("1.25"))):
        c = a*b/(a+b)
        # Product of position kernels integrated over all displacements.
        norm = (2*pi*(a+b))**mp.mpf("-1.5")
        radial = 4*pi*mp.quad(lambda t: t*t*mp.exp(-t*t/(2*c)), [0, mp.inf])
        check(abs(radial/(4*pi*pi*a*b)**mp.mpf("1.5")/norm-1) < mp.mpf("1e-45"),
              "three-dimensional normalization")
        for s in (-2, 0, 1, 3):
            # Negative step Fourier transform is pi*delta+i*pv(1/K).
            plate = mp.erfc(s/mp.sqrt(2*c))/2
            fourier = mp.mpf(".5")-mp.quad(
                lambda K: mp.exp(-c*K*K/2)*mp.sin(s*K)/K, [0, mp.inf])/pi
            worst = max(worst, abs(plate-fourier))
            for m in (4, 7, 10):
                h = mp.mpf(2)**(-m)
                R = mp.mpf("1.25")
                r = R+h*s
                L = r/h
                sigma = h*mp.sqrt(c)
                def ball(x):
                    erfs = (mp.erf((R+x)/(mp.sqrt(2)*sigma))+
                            mp.erf((R-x)/(mp.sqrt(2)*sigma)))/2
                    curvature = sigma/(x*mp.sqrt(2*pi))*(
                        mp.exp(-(R+x)**2/(2*sigma**2))-mp.exp(-(R-x)**2/(2*sigma**2)))
                    return erfs + curvature
                # Integrate the two surface endpoints independently, using
                # z=(r-r')/h for the spherical slices.
                sliced = mp.quad(lambda z: (1-z/L)*(
                    mp.exp(-z*z/(2*c))-mp.exp(-(2*L-z)**2/(2*c))),
                    [s, 6, min(15, L), L])/mp.sqrt(2*pi*c)
                worst = max(worst, abs(sliced-ball(r)))
                derivative = (h*mp.diff(ball, r)+
                              mp.exp(-s*s/(2*c))/mp.sqrt(2*pi*c))
                scales.append(max(abs(derivative),abs(ball(r)-plate))/h)
                count += 1
    check(worst < mp.mpf("1e-42"), "sphere and plate integrals")
    check(max(scales) < 1, "curvature including the differentiated expression")
    return count, mp.nstr(worst, 5), mp.nstr(max(scales), 5)


def scale_sums():
    # Discrete upper bounds for the amplitude and both phase errors,
    # including the lower endpoint of the fast phase.
    count = 0
    peak = Q(0)
    for j in range(12):
        d = Q(1, 2**j)
        for i in range(17):
            T = 2**i
            total = Q(T, 1)/(1+d*T)**6
            for z in range(i, 55):
                t = Q(2**z)
                total += (t+d*t*t)/(1+d*t)**6
            cost = total*d*(1+d*T)**2
            check(cost <= 4, "normal gain")
            peak = max(peak, cost)
            for l in range(j, 16):
                e = Q(1, 2**l)
                check(d*e/d/d <= 1 and e/d <= 1, "two widths")
            count += 1
    return count, float(peak)


if __name__ == "__main__":
    print("Geometry and shell signatures", geometry())
    print("Gaussian slices, maximum integral error and scaled error", *gaussian_test())
    print("Phase sums, peak", *scale_sums())
