#!/usr/bin/env python3
"""Algebraic identities and independent complex-resolvent checks for the note.

Use Python 3.10+, SymPy and mpmath. No network access or data files.
"""
import sys
import sympy as sp
import mpmath as mp


def zero(y, label):
    r = sp.factor(sp.simplify(y))
    if r != 0:
        raise ArithmeticError(f"{label}: {r}")
    print("PASS", label)


def identities():
    r,s,t,E = sp.symbols("r s t E", positive=True)
    u,v = r+s-t,r+s+t
    b=(r*r+t*t-s*s)/(2*r*t)
    zero(2*(1-b)/u+2*(1+b)/v-2/r, "resolvent Coulomb coefficient")
    zero(2*(1-b)/u**2-2*(1+b)/v**2+(2/r-2*b/t)*(1/v-1/u),
         "resolvent product cancellation")
    z,M = sp.symbols("z M",positive=True)
    t0=sp.symbols("eps",real=True)
    def ts(expr,n):
        return sp.series(expr,t0,0,n+1).removeO().expand()
    # Set m=1, t=eps and restore the powers of m afterwards.
    a=((1+t0)/(1-t0))**sp.Rational(1,4)
    cD = ts((a+1/a)/2,4)
    cR = ts((a-1/a)/2,5)
    v3=ts((1+t0)**sp.Rational(3,2),5)
    u3=v3.subs(t0,-t0)
    d = ts(t0*cD*6/(v3-u3),2)
    c = ts(cR*6/(t0*(v3+u3)),2)
    zero(d-2-t0**2/3, "difference-phase amplitude through second order")
    zero(c.subs(t0,0)-sp.Rational(3,2), "sum-phase amplitude at zero")
    alpha=sp.symbols("alpha",real=True)
    W=1+2*alpha*t0
    m=1+alpha*t0
    ds=d.subs(t0,t0/m)/sp.sqrt(m)
    cs=c.subs(t0,t0/m)/m**sp.Rational(5,2)
    zero(sp.integrate(ts(W*ds**2,3),(alpha,-1,1))/2-4,
         "vanishing cubic-order angular average of the direct defect")
    mix=ts(W*ds*cs,1)
    zero(mix-3*(1-alpha*t0),"returning mixed amplitude including Jacobian")
    zero(mix.subs(alpha,-1)-mix.subs(alpha,1)-6*t0,
         "mixed fixed-endpoint difference")
    x=sp.symbols("x",positive=True)
    f=sp.sin(x)-x*sp.cos(x)
    microscopic=x*(sp.sin(x)**2+f*sp.cos(x)/x)-f*(x*sp.sin(x)+sp.cos(x))/x**2
    rhs=-x*sp.cos(2*x)+sp.sin(2*x)+sp.diff(sp.sin(2*x)/(2*x),x)
    zero(sp.trigsimp(microscopic-rhs),"microscopic exchange integrand")
    zero(sp.diff((sp.sin(x)/x)**2,x)+2*f*sp.sin(x)/x**3,
         "returning term and LDA cancellation")
    p,q=sp.symbols("p q",positive=True)
    s0=p**2+q**2-1
    T=sp.Rational(2,3)*(p**3-q**3)
    D=p*p-q*q
    tau=p-q
    y=(p+q)/2
    # r=1, suppress the common pi^-3 and the arbitrary distance test.
    converted=s0/(8*D)*16*p*q*(p+q)**2/(4*p*q)*2/T**2
    original=(2*y*y+tau**2/2-1)*D/(4*tau**4*(y*y+tau**2/12)**2)
    zero(converted-original,"squared kernel to positive-time Kepler measure")
    zero(T-2*tau*(y**2+tau**2/12),"both branches in signed coordinates")
    zero(sp.Rational(1,96)+sp.Rational(1,12)-sp.Rational(1,48)-sp.Rational(7,96),
         "contact and distance constants")
    if not (sp.Rational(2,5)<sp.Rational(5,12)<sp.Rational(9,20)<sp.Rational(1,2)):
        raise ArithmeticError("spectral and outer scales")
    print("PASS ordering of the two moving cutoffs")
    # Constants for the transfer in nuclear units, times the common pi**3 or pi**2.
    A=sp.Rational(7,96)
    B=sp.Rational(3,4)*2**(-sp.Rational(7,2))
    zero(4*A/3-sp.Rational(7,72), "ball coefficient at R=Z**(1/3)/log Z")
    zero(16*B*(1-1/sp.sqrt(2))-3*(sp.sqrt(2)-1)/4,
         "absolute oscillatory integral on a dyadic shell")
    p=sp.Rational(4,15)
    zero(-sp.Rational(2,3)+5*p/2, "annular trace error at the power threshold")
    zero(-sp.Rational(1,3)+5*p/4, "distant mixed error at the power threshold")
    R=sp.symbols("R",positive=True)
    ball=sp.pi*(4*t+R)*(2*t-R)**2/12
    zero(sp.integrate(ball/(sp.pi*t**5),(t,R/2,sp.oo))-1/R,
         "ball integral for the interaction commutator")
    a=sp.symbols("a",positive=True)
    G=sp.Matrix([[a,t],[t,E]])
    Q=sp.diag(1,0)
    I=sp.eye(2)
    diff=Q*(I-G)*Q+(I-Q)*G*(I-Q)-(G-Q)**2-G*(I-G)
    if sp.simplify(diff) != sp.zeros(2):
        raise ArithmeticError("Pauli discrepancy certification")
    print("PASS example of the Pauli block identity")
    # The potential part of [H,[H,f]] in one coordinate has a positive sign.
    y,h=sp.symbols("y h",positive=True)
    f,V,u=(sp.Function(a)(y) for a in ("f","V","u"))
    def H(v):
        return -h*h*sp.diff(v,y,2)/2+V*v
    def c1(v):
        return H(f*v)-f*H(v)
    c2=H(c1(u))-c1(H(u))
    expected=h**4*(sp.diff(f,y,2)*sp.diff(u,y,2)+sp.diff(f,y,3)*sp.diff(u,y)
                  +sp.diff(f,y,4)*u/4)+h*h*sp.diff(f,y)*sp.diff(V,y)*u
    zero(c2-expected,"double commutator, one-dimensional product rule")
    eta=sp.symbols("eta",positive=True)
    zero(r**-4*(r**(-sp.Rational(1,2)))**-3*(eta*r)-eta*r**(-sp.Rational(3,2)),
         "pointwise dilation in nuclear coordinates")
    zero(-sp.Rational(2,3)+sp.Rational(4,9)*sp.Rational(3,2),
         "pointwise leading comparison radius")
    zero(-sp.Rational(2,3)+sp.Rational(1,3)*2,
         "pointwise oscillation radius")


def resolvent_checks():
    mp.mp.dps=65
    worst=mp.mpf(0)
    for hh,ee in (("0.37","0.018"),("0.61","0.125"),("0.83","0.6"),("1.3","1.7")):
        h,E=mp.mpf(hh),mp.mpf(ee)
        k=mp.sqrt(2*E)
        nu=1/(h*k)
        z=lambda w:-1j*k*w/h
        # Kummer regular solution and outgoing Whittaker solution.
        def A(w):
            return w*mp.exp(-z(w)/2)*mp.hyp1f1(1-1j*nu,2,z(w))
        def F(w):
            return mp.gamma(1-1j*nu)*mp.whitw(1j*nu,mp.mpf(".5"),z(w))
        for uu,vv in (("0.32","2.45"),("1.79","2.18")):
            u,v=mp.mpf(uu),mp.mpf(vv)
            t=(v-u)/2
            av,bv=A(v),mp.diff(A,v)
            au,bu=A(u),mp.diff(A,u)
            fv,df=F(v),mp.diff(F,v)
            wronskian=bv*fv-av*df
            kernel=(bu*fv-au*df)/(2*mp.pi*h*h*t)
            actual=mp.im(kernel)/mp.pi
            predicted=(bu*av-au*bv)/(2*mp.pi*h**4*t*(-mp.expm1(-2*mp.pi*nu)))
            mismatch=abs(actual-predicted)/max(1,abs(actual),abs(predicted))
            worst=max(worst,abs(wronskian-1),mismatch)
    if worst>mp.mpf("1e-52"):
        raise ArithmeticError("Whittaker normalization")
    print("PASS 8 complex outgoing Green function and Wronskian comparisons")
    print("Largest absolute Wronskian or scaled density residual:",mp.nstr(worst,6))


if __name__=="__main__":
    print("Python",sys.version.split()[0],"SymPy",sp.__version__,"mpmath",mp.__version__)
    identities()
    resolvent_checks()
    print("These are algebra and normalization checks, not uniform asymptotic bounds.")
