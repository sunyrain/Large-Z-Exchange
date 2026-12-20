"""Independent finite checks for Linear-Exchange.tex.

The origin enclosure uses integer arithmetic, including its square/cube
root comparisons. The orbital tests below are checks of finite formulas.
The propagation bounds and limiting arguments remain analytic.
"""
from fractions import Fraction as Fr
from math import comb, factorial, isqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def origin_pair(n, m):
    """Numerator and denominator of pi times the shell pairing at zero."""
    require(1 <= n <= m, "positive ordered shell indices")
    if m == n:
        return 1, n**5
    a, b = m-n, m+n
    s = 0
    # Horner evaluation of a homogenous polynomial of degree n-1 in a²,b².
    aa, bb, bpow = a*a, b*b, 1
    for j in reversed(range(n)):
        s = comb(m-1, n-1-j)*comb(m+j, j)*bpow - aa*s
        bpow *= bb
    return 4*a**(m-n)*s, n*n*m*b**(m+n)


def root_bounds(x, degree, scale=10**19):
    """An outward decimal interval for a nonnegative rational root."""
    require(x >= 0, "root argument")
    i = (x.numerator*scale**degree)//x.denominator
    if degree == 2:
        q = isqrt(i)
    else:
        a, b = 0, i+1
        while a+1 < b:
            m = (a+b)//2
            if m**degree <= i:
                a = m
            else:
                b = m
        q = a
    lo, hi = Fr(q, scale), Fr(q+1, scale)
    require(lo**degree <= x <= hi**degree, "outward root")
    return lo, hi


def pi_interval():
    """Machin formula using alternating-series endpoints."""
    def angle(q):
        s = sum(Fr((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(20))
        return s, s+Fr(1, 41*q**41)
    a, b = angle(5)
    c, d = angle(239)
    return 16*a-4*d, 16*b-4*c


def origin_enclosure(N):
    scale = 10**22
    total = 0
    for m in range(1, N+1):
        for n in range(1, m+1):
            num, den = origin_pair(n, m)
            total += (1+(m != n))*num*scale//den
    # Each pair was rounded down once, including its multiplicity.
    lo, hi = Fr(total, scale), Fr(total+N*(N+1)//2, scale)
    # Triangle inequality for the weighted columns after multiplication
    # by sqrt(pi). A single shell has norm n^(-5/2).
    err = root_bounds(Fr(4, 9*N**3), 2)[1]
    p, q = pi_interval()
    col = root_bounds(lo, 2)[0]-err
    require(col > 0, "positive lower norm bound")
    xlo = col**2/q
    xhi = (root_bounds(hi, 2)[1]+err)**2/p
    z = sum(Fr(1, n**3) for n in range(1, N+1))
    zlo, zhi = z+Fr(1, 2*(N+1)**2), z+Fr(1, 2*N**2)
    llo = root_bounds(Fr(81, 4)*zlo**4/q**5, 3)[0]
    lhi = root_bounds(Fr(81, 4)*zhi**4/p**5, 3)[1]
    return {
        "pi_X_N": (lo, hi),
        "X": (xlo, xhi),
        "L": (llo, lhi),
        "D": (xlo-lhi, xhi-llo),
        "Dprime": (Fr(8, 3)*llo-2*xhi, Fr(8, 3)*lhi-2*xlo),
    }


def decimal_bounds(interval, digits=8):
    scale = 10**digits
    a, b = interval
    def decimal(n):
        q, r = divmod(abs(n), scale)
        return ("-" if n < 0 else "")+f"{q}.{r:0{digits}d}"
    return f"[{decimal((scale*a)//1)}, {decimal(-((-scale*b)//1))}]"



def check_origin():
    """Check the coefficient extraction against the untransformed integral."""
    count = 0
    for m in range(1, 10):
        for n in range(1, m+1):
            # Monomials in the two generalized Laguerre polynomials before
            # collecting the two-variable generating function.
            moment = sum(Fr(comb(n, i+1)*comb(m, j+1)*factorial(i+j+1),
                            factorial(i)*factorial(j))
                         *Fr(-2, n)**i*Fr(-2, m)**j*Fr(m*n, m+n)**(i+j+2)
                         for i in range(n) for j in range(m))
            require(Fr(*origin_pair(n, m)) == 4*moment/(n*m)**4, "origin moment")
            count += 1
    four = sum((1+(m != n))*Fr(*origin_pair(n, m))
               for m in range(1, 5) for n in range(1, m+1))
    require(four == Fr(2418303006147979, 1921161110400000) < Fr(9, 8)**2,
            "four-shell sign test")
    require((Fr(9, 8)+Fr(1, 12))**2/3 < Fr(49, 100), "exchange < 0.49")
    require(Fr(81, 4)*sum(Fr(1, k**3) for k in range(1, 6))**4/Fr(22, 7)**5 > Fr(1, 8),
            "LDA > 0.50")
    published = {
        "pi_X_N": ("1.29621279", "1.29621280"),
        "X": ("0.41226374", "0.41293109"),
        "L": ("0.51696182", "0.51696211"),
        "D": ("-0.10470", "-0.10403"),
        "Dprime": ("0.55270", "0.55404"),
    }
    box = origin_enclosure(128)
    for key, (a, b) in box.items():
        lo, hi = map(Fr, published[key])
        require(lo < a < b < hi, f"origin interval {key}")
    print(f"Origin: {count} independent moments, 8256 rational shell pairs")
    print(f"  D(0) in {decimal_bounds(box['D'])}, D'(0+) in {decimal_bounds(box['Dprime'])}")


def check_shells():
    """Parabolic addition formula against the standard spherical resolution."""
    import sympy as sy
    L, A = sy.laguerre, sy.assoc_laguerre
    r, s, z, v = sy.symbols("r s z v")
    for n in range(1, 7):
        # z is the direction cosine here. Remove exp(-(r+s)/n)/(pi*n^4).
        parabolic = sum(L(j, 2*r/n)*L(j, s*(1+z)/n)*L(n-1-j, s*(1-z)/n)
                        for j in range(n))
        spherical = sum(sy.Rational((2*j+1)*factorial(n-j-1), factorial(n+j)) *
                        (4*r*s/n**2)**j*A(n-1-j, 2*j+1, 2*r/n)*A(n-1-j, 2*j+1, 2*s/n)
                        * sy.legendre(j, z) for j in range(n))
        require(sy.expand(parabolic-spherical) == 0, "spherical and parabolic kernels")
        diagonal = sum(L(j, 2*r/n)**2 for j in range(n))
        require(sy.expand(parabolic.subs({s: r, z: 1})-diagonal) == 0, "shell diagonal")
        mass = sum(sy.Rational(4, n**4)*q*factorial(i+2)*sy.Rational(n, 2)**(i+3)
                   for (i,), q in sy.Poly(diagonal, r).terms())
        require(mass == n*n, "single-spin shell multiplicity")
        # Characteristic function of the Hermite square. The Gaussian
        # factor is removed before taking polynomial moments.
        u = sy.symbols("u")
        j = n-1
        moments = sum(q*(-1)**(i//2)*sy.hermite(i, u)/2**i
                      for (i,), q in sy.Poly(sy.hermite(j, v)**2, v).terms())
        require(sy.expand(moments/(2**j*factorial(j))-L(j, 2*u*u)) == 0,
                "Hermite characteristic function")
    print("Hydrogen: 6 kernel identities, diagonals, masses and Hermite transforms")


def check_local_terms():
    """Moving endpoint, short-time primitive and normalization in exact algebra."""
    import sympy as sy
    x, t, k, e, r, R = sy.symbols("x t k e r R", positive=True)
    a, b, c, p, y, d, l = sy.symbols("a b c p y d l")
    sn, cs = sy.sin, sy.cos
    f0 = (sn(x)-x*cs(x))/x**3
    primitive = (sy.log(x)-sy.Ci(2*x)-cs(2*x))/36+sn(2*x)/(12*x)
    coeff = -2*x*f0*(x*sn(x)/18+cs(x)/12)
    require(sy.trigsimp(sy.diff(primitive, x)-coeff) == 0, "Laplacian primitive")
    require(sy.simplify(sy.limit(primitive, x, 0)
                        -(5-sy.EulerGamma-sy.log(2))/36) == 0, "lower endpoint")
    require(sy.trigsimp(sy.diff((1-(sn(x)/x)**2)/2, x)-f0*sn(x)) == 0,
            "linear LDA subtraction")
    # Adding one arbitrary extra coefficient checks the finite part is
    # independent of all terms starting at order four in the distance.
    for sign in (-1, 1):
        A = sign*a
        u = e-A*e**2+(2*A*A-b)*e**3+c*e**4
        require(sy.series(u+A*u**2+b*u**3-e, e, 0, 4).removeO() == 0,
                "time inversion")
        edge = (1/u**2-1/e**2)/2-A*(1/u-1/e)
        require(sy.simplify(sy.series(edge, e, 0, 1).removeO()
                            - A/e - b + 3*a*a/2) == 0, "signed strip")
    # Test a general nonscalar Hessian. These six quadrature directions
    # integrate all the required terms of degree at most two exactly.
    g = sy.Matrix(sy.symbols("g0:3"))
    H = sy.Matrix(3, 3, sy.symbols("h0:9"))
    terms = []
    for i in range(3):
        for s in (-1, 1):
            xi = s*k*sy.eye(3)[:, i]
            aa = -xi.dot(g)/(2*k**2)
            bb = g.dot(g)/(8*k**2)-xi.dot(H*xi)/(6*k**2)-xi.dot(g)**2/(8*k**4)
            q = xi-g*t/2-H*xi*t**2/6
            require(sy.series(q.dot(q)-k*k*(1+aa*t+bb*t*t)**2,
                              t, 0, 3).removeO().expand() == 0, "trajectory distance")
            terms.append((aa, bb))
    require(sy.simplify(sum(aa**2-bb for aa, bb in terms)/6-H.trace()/18) == 0,
            "angular logarithm")
    boundary = sum(bb-3*aa**2/2 for aa, bb in terms)/6
    require(sy.simplify(boundary+g.dot(g)/(24*k**2)+H.trace()/18) == 0,
            "angular moving boundary")
    # Coulomb Kepler calculation in B3, with the exact upper-strip constant.
    w, z = sy.symbols("w z")
    F = 9*w*((1+w*w)**2-4*w*w*z*z)/(32*(1+3*w*w)**2)
    require(sy.simplify(sy.integrate(F, (z, -1, 1))-w/16-w/(2*(1+3*w*w)**2)) == 0,
            "Coulomb angle integration")
    far = (sy.integrate(w/(2*(1+3*w*w)**2), (w, 0, sy.oo))
           + sy.integrate((4*z*z-2)/64, (z, -1, 1)))
    require(far == sy.Rational(1, 16), "Kepler far constant")
    require(far+sy.Rational(1, 96) == sy.Rational(7, 96), "Coulomb density")
    # Removing the moving root on the two branches.
    u0, u1, G = sy.symbols("u0 u1 G", positive=True)
    radial = (u0+u1)/2-(u1-u0)*cs(t)/2
    require(sy.trigsimp(sy.diff(radial, t)**2-(radial-u0)*(u1-radial)) == 0,
            "regularized radial coordinate")
    v = 12-d*y
    pv = (3-d)+(3-d)**2-v
    require(sy.simplify((-d*v/2+y*pv)/d-(y*y-7*y-6+3*d*y/2)) == 0,
            "TF end Riccati equation")
    print("Local terms: time inversion, regularization, six-direction averages, Kepler limit")


def check_cycles():
    """High-precision diagnostics independent of the angular closed form.

    For rational angles sum all cycles in each residue class using the
    untwisted cosecant-square formula. This check is separate from the
    certified rational enclosure of the density and slope at the nucleus.
    """
    import mpmath as mp

    def closed(a, z):
        b = 2*mp.pi*(a % p)/p
        u = mp.pi-b
        if not z:
            return u*u/2-mp.pi**2/6
        return (mp.pi*mp.exp(1j*u*z)/mp.sin(mp.pi*z)
                * (mp.pi*mp.cot(mp.pi*z)-1j*u)-1/z**2)

    def weight(j, z):
        if j == 0 and not z:
            return (mp.pi/p)**2/3
        return (mp.pi/p)**2/mp.sin(mp.pi*(j+z)/p)**2-(1/z**2 if j == 0 else 0)

    def coef(j):
        return mp.mpf(comb(2*j, j))/4**j

    count = blocks = 0
    with mp.workdps(74):
        for p in (1, 2, 3, 5, 8):
            for z in (-mp.mpf("0.5"), -mp.mpf(2)/11, mp.mpf(0),
                      mp.mpf("1e-6"), mp.mpf(2)/7, mp.mpf("0.5")):
                coeffs = [weight(j, z) for j in range(p)]
                for a in range(-p, p+1):
                    ref = sum(w*mp.exp(2j*mp.pi*j*a/p) for j, w in enumerate(coeffs))
                    require(abs(ref-closed(a, z)) < mp.mpf("1e-55"), "cycle sum")
                    count += 1
                # Independent resummation with an exact periodic return.
                # Include the diagonal q=1 and a nonresonant base angle.
                b, J, sigma = mp.mpf(2)/9, 40, mp.mpf(3)/5
                modes = {m: closed(m, z)*mp.exp(1j*m*b) for m in range(-J, J+1)}
                terms = []
                for j in range(J+1):
                    require(sum(coef(i)*coef(j-i) for i in range(j+1)) == 1,
                            "angular probability")
                    terms.append(sum(coef(i)*coef(j-i)*modes[2*i-j]
                                     for i in range(j+1)))
                for q in (mp.mpf(2)/3, mp.mpf(1)):
                    exact = mp.sqrt(sigma)*sum(
                        w/abs(1-sigma*q*mp.exp(1j*(b+2*mp.pi*j/p)))
                        for j, w in enumerate(coeffs))
                    truncated = mp.sqrt(sigma)*sum(
                        t*(sigma*q)**j for j, t in enumerate(terms))
                    require(abs(truncated-exact) <= mp.pi**2*sigma**(J+mp.mpf(3)/2)/(1-sigma),
                            "damped angular tail")
                    require(abs(mp.im(truncated)) < mp.mpf("1e-60"), "cycle reality")
                    blocks += 1
    print(f"Cycle diagnostics: {count} twisted sums and {blocks} damped Newton blocks")


def check_matching():
    from sympy import Rational as Q, simplify
    # The distance cutoff is M^(-1/10). Take sigma = 1 - M^-1.
    require(-1+3*Q(1, 10) < 0, "inverse-distance smoothing")
    require(Q(1, 10)+(Q(1, 10)-1)/2 <= -Q(1, 4), "far HS pairing")
    # Positive powers of h in the growing nuclear ball.
    e, L, T, b = Q(1, 2), Q(1, 128), Q(1, 4), Q(1, 1024)
    exponents = [e/6-5*L/4, 2-e-3*T-3*L, T-3*L]
    require(min(exponents) >= Q(1, 16), "nuclear compression")
    require(min(Q(1, 16)-3*L/2, L-3*b) > 0, "absolute density integral")
    # The three reported mass coefficients in units of pi^(-2).
    K, screening = Q(7, 24), Q(4, 36)
    require(K/screening == Q(21, 8), "sign transition")
    require(2*K-screening == Q(17, 36), "signed coefficient")
    require(2*K+screening == Q(25, 36), "absolute coefficient")
    require(2*Q(2, 3)*K == Q(7, 18), "double logarithm")
    require(1-3*Q(1, 4)/2 > Q(1, 5), "transition domination")
    require(simplify(1-5*Q(2, 3)/2) == -Q(2, 3), "TF core error")
    print("Scaling: core and angular errors, signed/absolute mass and double logarithm")


if __name__ == "__main__":
    check_origin()
    check_shells()
    check_local_terms()
    check_cycles()
    check_matching()
