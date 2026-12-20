"""Independent finite checks for Nonradial-Exchange.tex.

The matrices use exact rational arithmetic. No sampling of physical densities
or semiclassical limits is used to justify a continuum estimate.
"""
from fractions import Fraction
from itertools import combinations, product

from sympy import Matrix, Rational as Q, diag, eye, integrate, oo, pi, simplify, symbols, zeros

from check_blocks import compressions, lift, states


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def reflection(vector):
    v = Matrix(vector)
    return eye(len(vector)) - 2*v*v.T/v.dot(v)


def norm2(A):
    return sum(x*x for x in A)


def four_cycle():
    """Keep the order of all four factors and include both HS pairings."""
    n = 7
    h = Q(1, 16)
    U = reflection([1, 2, 3, 5, -1, 1, -4])
    S = U*diag(1, Q(1, 3), 0, Q(2, 5), Q(1, 7), Q(1, 2), 1)*U.T
    D = S*S
    blocks = ((0, 6), (1,), (2, 5), (3,), (4,))
    bands = range(len(blocks))
    P = [diag(*[int(j in block) for j in range(n)]) for block in blocks]
    require(sum(P, zeros(n)) == eye(n) and any(p*D != D*p for p in P), "band setup")
    v = [h*2**i*(p*D).trace() for i, p in enumerate(P)]
    X = {idx: 0 for idx in product(bands, repeat=4)}
    total = negative = 0
    for r, p in enumerate([Q(1, 6), Q(1, 2), Q(1, 3)], 1):
        V = reflection([j+r if j % 2 else r-2*j for j in range(n)])
        L = V[:, :2*r]*V[:, :2*r].T
        require(L*L == L == L.T, "local projection")
        M = [L*proj*S for proj in P]
        direct = {(i, j): M[i]*M[j].T for i, j in product(bands, repeat=2)}
        crossed = {(i, j): M[i].T*M[j] for i, j in product(bands, repeat=2)}
        signed = 0
        for i, j, k, l in X:
            left = sum(a*b for a, b in zip(direct[i, j], direct[k, l].T))
            right = sum(a*b for a, b in zip(crossed[j, k], crossed[l, i].T))
            require(left == right, "cyclic order")
            signed += left
            negative += int(bool(left < 0))
            X[i, j, k, l] += p*abs(left)
        require(signed == norm2(L*D*L), "full band expansion")
        total += p*signed

    def edge(i, j):
        return Q(1, 2)**abs(i-j)*v[max(i, j)]

    for (i, j, k, l), x in X.items():
        # Here the integrated product norm bound has the common constant 1/h.
        y = h*x
        require(y*y <= min(edge(i, j)*edge(k, l), edge(j, k)*edge(l, i)), "pairings")
        gap = abs(i-j)+abs(j-k)+abs(k-l)+abs(l-i)
        require(y <= Q(17, 20)**gap*(v[i]+v[j]+v[k]+v[l]), "majorant")
    require(0 < total < sum(X.values()) and negative > 0, "signed terms")
    require(h*sum(X.values()) <= 4*Q(37, 3)**3*sum(v), "uniform bound")
    return len(X), negative


def two_seas():
    """Noncommuting filled seas, trial states on both sides, and an exact zero."""
    d = [-2, Q(-1, 10), Q(-1, 40), 0, Q(1, 24), Q(1, 9), 2]
    n = len(d)
    H = diag(*d)
    Q0 = diag(*[int(bool(x < 0)) for x in d])
    a, u = Q(1, 8), Q(1, 4)
    wide = diag(*[int(bool(abs(x) <= u)) for x in d])
    require((Q0*wide).trace() == 2, "negative band")
    count = 0
    for sign in (-1, 1):
        E = diag(*[int(bool(abs(x) <= a) and bool(x < 0) == (sign < 0)) for x in d])
        require((E*Q0).trace() == (E.trace() if sign < 0 else 0), "band sign")
        for j in range(1, 7):
            # A rational orthogonal change near the identity. The perturbation
            # has a definite sign although neither sea commutes with the other.
            U = reflection([5000, j, -2, 3, j, 1, j+2])*diag(-1, 1, 1, 1, 1, 1, 1)
            ds = [x-sign*Q(1, 3) for x in d]
            Hs = U*diag(*ds)*U.T
            Qs = U*diag(*[int(bool(x < 0)) for x in ds])*U.T
            W = H-Hs
            gap = (Hs*(Q0-Qs)).trace()
            upper = (W*(Qs-Q0)).trace()
            require(Qs*Q0 != Q0*Qs and 0 < gap <= upper, "endpoint variational estimate")
            V = reflection([j+1, -1, j+2, 1, 1, -2, j])
            f = V*diag(*[Q(i, j) if i <= j else 0 for i in range(n)])*V.T
            Pi = V*diag(*[int(0 < i <= j) for i in range(n)])*V.T
            m = Q(1, 4)
            shift = sign*W - m*f*f
            require(shift == shift.T and all(shift[:i, :i].det() > 0 for i in range(1, n+1)),
                    "definite perturbation")
            trial = Q0 + sign*E*f*f*E
            require((Hs*(trial-Qs)).trace() >= 0, "trial energy")
            require(f*E != E*f and f*Pi == f, "cutoff setup")
            B = f*E*f
            require(m*norm2(B) <= a*B.trace()+gap, "localized HS estimate")
            low, high = norm2(wide*f*E), norm2((eye(n)-wide)*f*E)
            require(low+high == B.trace(), "window split")
            require(low == (Pi*wide*Pi*B).trace(), "trace localization")
            require(low**2 <= norm2(Pi*wide*Pi)*norm2(B), "HS to trace")
            require(high*u**2 <= norm2(H*f*E), "complement energy")
            count += 1
    return count



def two_blocks():
    """Nuclear estimate in a two-fermion sector including coherences."""
    G = diag(*[Q(i, 42) for i in (25, 25, 16, 16, 1, 1)])
    H = diag(1, 1, 0, 0, 0, 0)
    L = eye(6)-H
    count = 0
    for F, state in product(compressions(), states()):
        N, C = lift(F), lift(L*F*H)
        n, m = (F*G).trace(), (F*H).trace()
        b = (F*(H*(eye(6)-G)+L*G)).trace()
        require(m <= 2*n and b <= 2*(F*G*(eye(6)-G)).trace(), "occupations")
        x2 = (state*C*C.T).trace()
        require(0 <= x2 <= m*(F*L*G).trace(), "one reverse transition")
        omega = (state*(N*C-C*N)).trace()
        require(omega == (state*(C.T*C-C*C.T)).trace(), "commutator")
        free = (F*F*G-F*G*F*G).trace()
        ordered = (state*(N*N-lift(F*F))).trace()
        deficit = n*n - (F*G*F*G).trace() - ordered
        require(free-omega <= 2*b and max(0, deficit-2*b)**2 <= 4*m*m*b, "two blocks")
        require(deficit <= n*n and max(0, deficit)**2 <= 36*n*n*b, "nuclear cap")
        count += 1
    return count


def local_identities():
    from sympy import Function, diff, sqrt

    r, t, h, d, q, beta = symbols("r t h d q beta", positive=True)
    overlap = pi*(4*t+r)*(2*t-r)**2/12
    require(simplify(integrate(overlap/(pi*t**5), (t, r/2, oo))) == 1/r, "balls")
    r0 = (beta/q)**Q(1, 3)
    cap = integrate(t*q**2, (t, 0, r0)) + integrate(beta*q/t**2, (t, r0, oo))
    require(simplify(cap**3) == Q(27, 8)*beta**2*q**4, "maximal integral")
    band = (integrate(t*d/h**3, (t, 0, h)) +
            integrate(d/(h*t), (t, h, h/d)) + integrate(t**-2, (t, h/d, oo)))
    from sympy import log
    require(simplify(band - d/h*(Q(3, 2)-log(d))) == 0, "small band")
    rc = h/sqrt(d)
    large = (integrate(t*d**Q(3, 2)/h**3, (t, 0, rc)) +
             integrate(t**-2, (t, rc, oo)))
    require(simplify(large) == 3*sqrt(d)/(2*h), "large band")

    w, v, b = [Function(s)(t) for s in ("w", "v", "b")]
    M, V = symbols("M V")
    original = -h**2*diff(w*v, t, 2)/2 + (M + h**2*diff(w*b, t, 2)/(2*w*b))*w*v
    shifted = -h**2*diff(v, t, 2)/2 + (V + h**2*diff(b, t, 2)/(2*b))*v
    first = h**2*diff(w, t)/w*(diff(v, t)-diff(b, t)*v/b)
    require(simplify(original/w-shifted+first-(M-V)*v) == 0, "density conjugation")

    # Differentiate the lift itself. The input variables have independent jets.
    vector = Matrix([v, b, w])
    length = vector.dot(vector)
    lifted = Matrix([*(2*vector/(1+length)), (1-length)/(1+length)])
    require(simplify(lifted.dot(lifted)-1) == 0, "sphere constraint")
    require(simplify(norm2(lifted.diff(t))-4*norm2(vector.diff(t))/(1+length)**2) == 0,
            "lift energy")
    # The divergence of the Pohozaev field at a jet with trace(Hess v) = d v.
    position = Matrix(symbols("x1:4"))
    gradient = Matrix(symbols("p1:4"))
    a, c, e, f, g = symbols("a c e f g")
    H = Matrix([[a, c, e], [c, f, g], [e, g, d*v-a-f]])
    divergence = (gradient.dot(gradient)+position.dot(H*gradient)
                  + position.dot(gradient)*H.trace()
                  - Q(3, 2)*(gradient.dot(gradient)+d*v**2)
                  - position.dot(H*gradient+d*v*gradient))
    require(simplify(2*divergence+gradient.dot(gradient)+3*d*v**2) == 0,
            "Pohozaev sign")
    return 8



def vertices(lines, allowed):
    """Exact vertices of the line arrangement inside a closed polygon."""
    result = set()
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        det = a*e-b*d
        if det:
            x, y = Fraction(c*e-b*f, det), Fraction(a*f-c*d, det)
            if allowed(x, y):
                result.add((x, y))
    return result


def scales():
    """Check piecewise-affine powers at every vertex, not a sampled grid."""
    R = Fraction
    # x = log_D B, y = log_D s. For x < -1 both annuli are inner,
    # so the expressions agree with x = -1.
    planes = [(1, 0, -1), (2, 0, 1), (1, 0, 0), (1, 1, 0),
              (0, 2, -7), (0, 1, 0), (0, 1, 1)]
    cases = vertices(planes, lambda x, y: -1 <= x <= R(1, 2) and R(-7, 2) <= y <= 1)
    for x, y in cases:
        r = min(-(x+y), -4*(x+y)) - min(-x, -4*x)
        f = y+r/2
        if y >= 0:
            require(-4*y <= r <= -y, "outward ratio")
        if y <= 0:
            require(-y <= r <= R(3, 2)-y, "inward ratio")
        require(f <= R(1, 2) and r+f <= 4, "long family")
        require(max(4-r-f, 1-2*f) <= 9, "residual test")
        if y == R(-7, 2):
            require(f <= -1, "centrifugal cutoff")
    require(len(cases) == 10, "scale vertices")

    # Window bounds in powers of lambda^xi. x = log_(lambda^xi) B.
    for x in (R(-1, 32), R(0), R(1, 32)):
        k2, w = max(-x, -4*x), max(0, -4*x)
        h = -x-k2/2  # relative to lambda
        width = k2+h+R(1, 2)-w
        shift = 2*h+R(1, 2)-w
        require(min(width, shift) >= R(5, 16), "screening dilation")
    require((R(5, 16)-R(1, 16))/2 == 2*R(1, 16) == R(1, 8), "wide split")

    # Every expression below is affine in sigma. At sigma=0 the lower
    # bounds merely vanish, and at 1/18 there is strict slack.
    nu = R(1, 1000)
    for sigma in (R(0), R(1, 18)):
        a = sigma/32
        p = a/32
        rho = p/16
        delta = rho/100000
        require(R(7, 2)*rho < nu/2 and R(17, 2)*rho < nu/2, "end transitions")
        require(rho*(1+R(1, 128)) <= a/16, "constant comparison range")
        require(min(R(1, 11)-3*a/16, a/2-3*a/16, a/32) >= p, "pressure powers")
        require(p-R(17, 2)*rho >= rho/2, "long residual")
        require(R(1, 12)-R(5, 2)*nu > R(1, 16), "nuclear mass window")
        require(min(R(2, 45)-nu, R(1, 5)-R(9, 2)*nu) > 0, "outer extension")
        # Before fixed logarithms, in powers of lambda relative to Z.
        margins = [p, 3*a, 3*sigma/40, rho/2048, 3*rho/128,
                   R(1, 48)-R(9, 2)*nu, R(1, 64)-R(9, 2)*nu, nu/2, 5*nu]
        require(min(margins) >= 3*delta, "final saving")
        if sigma:
            require(min(margins) > 3*delta > 0, "room for logarithms")
    return len(cases)


def main():
    count, negative = four_cycle()
    trials = two_seas()
    blocks = two_blocks()
    identities = local_identities()
    corners = scales()
    require((count, negative, trials, blocks) == (625, 796, 12, 27), "coverage")
    print(f"PASS  {count} four-band tuples with {negative} negative signed summands")
    print(f"PASS  {trials} noncommuting threshold trials and {blocks} two-block wedge tests")
    print(f"PASS  {identities} local identities and {corners} scale vertices")
    print("The conditional screening, regularity and continuum estimates require analytic review.")


if __name__ == "__main__":
    main()
