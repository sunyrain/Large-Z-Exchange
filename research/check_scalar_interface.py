"""Checks for Scalar-Interface.tex using two independent radial integrals."""
import mpmath as mp
import sympy as sp


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def coefficients():
    k, u, t = sp.symbols("k u t", positive=True)
    v = 1-u
    p, q = k+t*u, k-t*v
    lam, mu = (p**2-k**2)/2, (q**2-k**2)/2
    plus, minus = q*lam/(p+q), p*mu/(p+q)
    check(sp.factor(plus+minus-(p*q-k**2)/2) == 0, "log coefficient")
    check(sp.integrate(sp.cancel(plus+minus), (u,0,1)) == -t**2/12, "exact mean")
    for value, linear in ((plus,k*u/2), (minus,-k*v/2)):
        target = t*linear-t*t*u*v/4
        check(sp.factor(sp.series(value, t, 0, 3).removeO()-target) == 0, "weight series")
    log_moment = sp.integrate(u*v*sp.log(u), (u,0,1))
    const = -log_moment/2-sp.integrate((u**2+v**2)/4, (u,0,1))
    check(log_moment == -sp.Rational(5,36) and const == -sp.Rational(7,72), "averages")
    check(sp.factor(36*(const/3+sp.Rational(1,108))+sp.Rational(5,6)) == 0,
          "constant after integration")
    return True


def fock(k,p):
    if p == k:
        return mp.mpf(0)
    if p == 0:
        return k/mp.pi
    return (k*k-p*p)/(2*mp.pi*p)*mp.log((p+k)/abs(p-k))


def static(k,K):
    z = K/(2*k)
    logterm = (1-z*z)/(2*z)*mp.log(abs((1+z)/(1-z))) if z != 1 else 0
    return k/(2*mp.pi**2)*(1+logterm)


def independent(k,K,weight):
    # Integrate one momentum variable explicitly in each of the two
    # weighted terms. This avoids the t,u expansion of the manuscript.
    low = max(mp.mpf(0),k-K)
    split = max(low, min(k,K-k))
    first = max(k,K-k)
    def occupied(q):
        if q == k or q == 0:
            return mp.mpf(0)
        lower = max(k,K-q)
        return q*weight(k,q)*mp.log(K*(K+2*q)/((lower-q)*(lower+q)))
    def empty(s):
        if s == k:
            return mp.mpf(0)
        return s*weight(k,s)*mp.log(K*(2*s-K)/((s-k)*(s+k)))
    a = mp.quad(occupied, [low,split,k])
    b = mp.quad(empty, [first,K+k])
    return (a+b)/(2*mp.pi**2*K)


def transfer():
    mp.mp.dps = 72
    normal = []
    small = []
    large = []
    mean = []
    for k in (mp.mpf(".625"),mp.mpf("1.75")):
        avg = 3*mp.quad(lambda z: z*z*fock(k,z*k), [0,1])
        mean.append(abs(avg-k/(2*mp.pi)))
        for value in ("1e-8",".25","1","1.75","1.99999","2","2.00001","4","1000"):
            K = k*mp.mpf(value)
            exact = independent(k,K,lambda k,p: mp.mpf(1))
            normal.append(abs(exact/static(k,K)-1))
        for value in ("1e-2","1e-5","1e-8","1e-11"):
            K = k*mp.mpf(value)
            measured = independent(k,K,fock)
            leading = K*K/(36*mp.pi**3)*(mp.log(2*k/K)-mp.mpf(5)/6)
            small.append(abs(measured-leading)*k*k/K**4)
        for value in ("100","10000","1e6","1e8"):
            K = k*mp.mpf(value)
            average = independent(k,K,fock)/static(k,K)
            large.append(abs(average+k/(4*mp.pi))*K*K/k**3)
    check(max(mean) < mp.mpf("1e-63"), "mean occupied weight")
    check(max(normal) < mp.mpf("1e-50"), "constant weight normalization")
    check(max(small) < mp.mpf(".01"), "K^4 remainder")
    check(max(large) < 2, "high transfer tail")
    check(min(small) > mp.mpf("1e-9") and min(large) > mp.mpf("1e-9"),
          "nonzero measured remainders")
    return [(len(v),mp.nstr(max(v),9)) for v in (mean,normal,small,large)]


def inverse_jump():
    mp.mp.dps = 55
    peak = mp.mpf(0)
    for K in [mp.mpf(v) for v in ("-.125","0",".5","2","-3","5")]:
        value = mp.quad(lambda t: -mp.sign(t)*mp.exp(-abs(t)-1j*K*t)/2,
                        [20*j for j in range(-6,7)])
        peak = max(peak,abs(value-1j*K/(1+K*K)))
    # The omitted absolute integral over |t|>120 equals exp(-120).
    check(peak+mp.exp(-120) < mp.mpf("1e-49"), "inverse jump orientation")
    return mp.nstr(peak,5)


if __name__ == "__main__":
    print("Symbolic logarithmic and smooth coefficients", coefficients())
    print("Occupied mean, normalization, scaled low and high errors", transfer())
    print("Jump transform maximum error", inverse_jump())
