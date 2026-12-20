"""Finite tests for Cyclic-Distance.tex. No atomic estimates are assumed."""
from itertools import product
from math import prod

import mpmath as mp
import sympy as sp


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def matrix_checks():
    # Represent B in A's basis by an exact rotation.
    # Expansion coefficients are found by residues of the two by two pencil.
    z = sp.Symbol("z")
    tests = 0
    for p1, p2, q1, q2, x, y in [
        (9, 16, 4, 25, 3, 4), (4, 49, 16, 25, 5, 12),
        (9, 25, 1, 36, 12, 5), (1, 9, 4, 25, 8, 15),
    ]:
        U = sp.Matrix([[x, -y], [y, x]]) / sp.sqrt(x*x+y*y)
        pp, qq = [p1, p2], [q1, q2]
        A, B = sp.diag(*pp), sp.diag(*qq)
        M = sp.Matrix(2, 2, lambda i, j:
                      sp.sqrt(pp[i]*qq[j])*U[i, j]/(pp[i]+qq[j]))
        C = sp.diag(
            *map(sp.sqrt, pp)) * U * sp.diag(*map(sp.sqrt, qq))
        S, T = M*M.T, M.T*M
        require(A*M + M*B == C and S*M == M*T, "Sylvester")
        one = sp.eye(2)
        lower = 2*(A*S*(one-S).inv()+B*T*(one-T).inv()).trace()
        delta = A-U*B*U.T
        exact = sum(pp+qq)-sum(abs(e)*d for e,d in delta.eigenvals().items())
        require(exact >= lower, "positive bound")
        # Tr of the power of diag(p/(p-z)) U diag(q/(q+z)) U^t.
        den = sp.prod(t-z for t in pp)*sp.prod(t+z for t in qq)
        top = sp.expand(sum(
            pp[i]*qq[j]*U[i,j]**2*(pp[1-i]-z)*(qq[1-j]+z)
            for i in range(2) for j in range(2)))
        det_top = prod(pp+qq)
        prev, cur = 2, top
        flag = sp.Rational(1, 16)
        partial = sp.Integer(0)
        for k in range(1, 7):
            # Power recurrence has denominator den**k. The contour
            # z=it closes clockwise through the poles p1 and p2.
            residues = 0
            for p in pp:
                other = sum(pp)-p
                # Extract order k-1 in the Taylor series at this pole.
                pol = sp.Poly(cur.subs(z,z+p).expand(),z)
                co = [pol.nth(j)*(-1)**k for j in range(k)]
                for a, b in [(other-p,-1),(q1+p,1),(q2+p,1)]:
                    t = [sp.binomial(-k,j)*b**j/sp.Integer(a)**(k+j)
                         for j in range(k)]
                    co = [sum(co[j-r]*t[r] for r in range(j+1))
                          for j in range(k)]
                residues += co[-1]
            h = -2*residues/k
            if k in (1, 2):
                require(h == 2*(A*S**k+B*T**k).trace(), "pole coefficient")
            partial += h*flag**k
            tests += 1
            prev, cur = cur, sp.expand(top*cur-det_top*den*prev)
        # Append rank-one flags of squared overlap 1/16 to A and B.
        # Each k-fold cycle picks up exactly the kth power of that overlap.
        # At m=1, alpha=1/2, C < 4, so 3*sqrt(trA trB) bounds every |h_k|.
        f = sp.Matrix([sp.sqrt(flag), sp.sqrt(1-flag)])
        flagged = (sp.kronecker_product(sp.diag(1,0), A)
                   -sp.kronecker_product(f*f.T, U*B*U.T))
        ev = mp.eigsy(mp.matrix([[mp.mpf(str(y.evalf(60))) for y in row]
                                for row in flagged.tolist()]), eigvals_only=True)
        error = abs(sum(pp+qq)-sum(abs(e) for e in ev)-
                    mp.mpf(str(partial.evalf(60))))
        limit = 3*mp.sqrt(sum(pp)*sum(qq))*mp.mpf(16)**(-7)/(1-mp.mpf(1)/16)
        require(error < limit and 0 <= lower <= exact, "flagged tail")
    print("PASS exact residues", tests, "and four separate flagged spectra")


def arcs_checks():
    # The two-dimensional rotation sector has one pair of off-diagonal
    # entries. Compute its second-order coefficient by polynomial recursion.
    seen = 0
    for k in range(1, 9):
        n = 2*k
        for m in (1, 2, 3):
            w = [1+((m+2*j*j+j)%5) for j in range(n)]
            order = sum(w)
            # u=2^order, v=3^order makes every power integral.
            u, v = 2**order, 3**order
            d0, d1, d2 = sp.eye(2), sp.zeros(2), sp.zeros(2)
            J = sp.Matrix([[0,-1],[1,0]])
            for i, a in enumerate(w):
                P = sp.diag(2**a,3**a)
                sign = (-1)**i
                d0,d1,d2 = (d0*P, (d1+sign*d0*J)*P,
                            (d2+sign*d1*J-d0/2)*P)
            # Recursion must append on the same side as the new factor.
            total, bernoulli = 0, 0
            for i in range(n):
                for j in range(i+1,n):
                    z = sum(w[i:j])
                    sign = (-1)**(i+j+1)
                    total += sign*(2**z-3**z)*(2**(order-z)-3**(order-z))
                    bernoulli += sign*z*(order-z)
            require(d0.trace()==u+v and d1.trace()==0 and d2.trace()==-total,
                    "two-mode cyclic coefficient")
            require(bernoulli==sum(w[::2])*sum(w[1::2]), "diagonal coefficient")
            seen += 1
    print("PASS exact two-mode and diagonal coefficients", seen)


def I(z):
    pi=mp.pi
    return -1-(1-2*z)*pi*mp.cot(pi*z)+z*(1-z)*(pi/mp.sin(pi*z))**2


def kappa(k, alpha):
    z=[(alpha if j%2==0 else 1-alpha)/k for j in range(2*k)]
    # Pair the two possible starting parities of each arc length.
    return (2*k/mp.pi**2)*sum((-1)**(j+1)*(
        I(sum(z[:j]))+I(sum(z[1:j+1]))) for j in range(1,2*k))


def gap_checks():
    seen = 0
    for k in range(1,8):
        n=2*k
        for alpha in [mp.mpf(2)/9,mp.mpf(".5"),mp.mpf(".81")]:
            d=[(alpha if i%2==0 else 1-alpha)/k for i in range(n)]
            x=[sum(d[:j]) for j in range(n)]
            for r in [mp.mpf(".519"),mp.mpf("2.525")]:
                C=mp.matrix(n,n)
                L=mp.matrix(n,n)
                for i in range(n):
                    for j in range(n):
                        C[i,j]=mp.cosh(r*(mp.mpf(".5")-abs(x[i]-x[j])))
                    L[i,i]=mp.coth(r*d[i-1])+mp.coth(r*d[i])
                    for j in (i,(i-1)%n):
                        L[i,(2*j+1-i)%n]-=1/mp.sinh(r*d[j])
                require(mp.norm(L*C-2*mp.sinh(r/2)*mp.eye(n))<mp.mpf("1e-47"),
                        "periodic Green matrix")
                b=mp.matrix([(-1)**j for j in range(n)])
                ev=mp.eigsy(C,eigvals_only=True)
                require(0<ev[0]<ev[1] and mp.norm(C*b-ev[0]*b)<mp.mpf("1e-47"),
                        "alternating minimum")
                seen+=1
            val=kappa(k,alpha)
            require(val < kappa(k+1,alpha)<8*alpha*(1-alpha)/3, "rate order")
            def func(r):
                if not r:
                    return alpha*(1-alpha)
                f=2*k/(mp.coth(alpha*r/(2*k))+mp.coth((1-alpha)*r/(2*k)))
                return r*f/(4*mp.sinh(r/2)**2)
            other=8/mp.pi**2*mp.quad(func,[0,1,5,mp.inf])
            require(abs(val-other)<mp.mpf("1e-47"),"rate integral")
    print("PASS cyclic Green matrices",seen,"and rate integrals",seen//2)


def second_term():
    pi=mp.pi
    z=sp.Symbol('z')
    K=4/sp.pi**2*(-1-(1-2*z)*sp.pi*sp.cot(sp.pi*z)
                   +z*(1-z)*sp.pi**2/sp.sin(sp.pi*z)**2)
    require(sp.series(K,z,0,3).removeO()==8*z/3-4*z**2,"edge derivatives")
    a,b=sp.symbols('a b')
    Q=sp.Matrix([[2*a-b,-a,b],[-a,2*a-b,-a],[b,-a,2*a-b]])
    require(sp.expand(Q.det()-4*a*(a-b)**2)==0,"pinned Hessian determinant")
    a=24+12*pi-6*pi**2
    b=12-pi**2
    require(a>b>0,"curvatures")
    require(abs(a+mp.diff(I,mp.mpf(".25"),2)*2/pi**2)<mp.mpf("1e-50"),
            "quarter curvature")
    require(abs(b+mp.diff(I,mp.mpf(".5"),2)*2/pi**2)<mp.mpf("1e-50"),
            "half curvature")
    k2=4-8/pi-8/pi**2
    k3=mp.mpf(83)/9-40*mp.sqrt(3)/(3*pi)-12/pi**2
    require(abs(k2-kappa(2,mp.mpf(".5")))<mp.mpf("1e-50")
            and abs(k3-kappa(3,mp.mpf(".5")))<mp.mpf("1e-50"),"rates")
    coefficient=pi**mp.mpf("1.5")/(4*mp.sqrt(a)*(a-b))
    print("PASS rates",mp.nstr(k2,16),mp.nstr(k3,16),
          "second coefficient",mp.nstr(coefficient,16))
    # A quadrature diagnostic after scaling, not a bound on the integral.
    Q=mp.matrix([[2*a-b,-a,b],[-a,2*a-b,-a],[b,-a,2*a-b]])
    T=mp.inverse(mp.cholesky(Q).T)
    nodes,weights=mp.gauss_quadrature(6,"hermite")

    def scaled(s):
        result=mp.mpf(0)
        for j in product(range(len(nodes)),repeat=3):
            y=mp.matrix([nodes[l] for l in j])
            x=[0]+list(T*y/s)+[0]
            z=[mp.mpf("0.25")+1j*(x[l+1]-x[l]) for l in range(4)]
            K2=4/pi**2*(sum(map(I,z))-I(z[0]+z[1])-I(z[1]+z[2]))
            D=mp.fprod(pi*mp.exp((-1)**l*1j*pi*v/2)/mp.sin(pi*v)
                       for l,v in enumerate(z))
            w=mp.fprod(weights[l] for l in j)
            result+=w*mp.re(D*mp.exp(mp.fdot(y,y)-(K2-k2)*s*s))
        return result*mp.det(T)/(pi*(2*pi)**3)

    x,y=scaled(64),scaled(128)
    print("Scaled cyclic quadrature",mp.nstr(x,15),mp.nstr(y,15),
          "extrapolation",mp.nstr((4*y-x)/3,15))
    require(abs(y-coefficient)<abs(x-coefficient)/3
            and abs((4*y-x)/3-coefficient)<mp.mpf(".0002"),
            "large signal scaling")


if __name__=="__main__":
    mp.mp.dps=60
    matrix_checks()
    arcs_checks()
    gap_checks()
    second_term()
