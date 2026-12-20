"""Exact sign identities and optional circular endpoint from the TF certificate.

The differential inequalities and the passage through the Abel integral
are proved in TF-Angle.tex. This program does not sample any TF orbit.
"""
from fractions import Fraction as Q

import sympy as s

from check_tf_certificate import B, majorana, root_bracket


def verify(ok, name):
    if not ok:
        raise ArithmeticError(name)


def zero(expr, name):
    verify(s.cancel(expr) == 0, name)


def flow():
    p,v,y,Y = s.symbols('p v y Y')
    delta = 3-p
    F = p+p**2-v
    dotv = delta*v/2
    zero(((12-v)/delta).diff(p)*F+((12-v)/delta).diff(v)*dotv
         - (Y**2-7*Y-6+3*delta*Y/2).subs(Y,(12-v)/delta), 'endpoint equation')
    f = p*delta*y
    l = 2*f
    T = (5+3*p)*y-(1+p)-2*(3-2*p)*y*y
    dt = lambda g: g.diff(p) + T*g.diff(y)/l
    df = (5+3*p)/2-(p+1)/(2*y)
    vv = p+p**2-f
    zero(dt(f)-df,'first derivative')
    zero(dt(vv)*f-dotv.subs(v,vv),'same flow')
    zero(dt(df)-(3*s.S.Half-1/(2*y)+(p+1)*T/(4*f*y*y)), 'second derivative')
    A = 30*y*y-28*y+5
    k = p*A-18*y+5
    q = p-1
    j = 3*f*(dt(df)+1)-2*df**2-q*df+q**2
    zero(4*y*y*j+vv*k/p,'sign factor')
    M = s.cancel(l*dt(k))
    verify(s.degree(M,p)==2, 'elimination degree')
    zero((A*A*M).subs(p,(18*y-5)/A)-72*y**3*(510*y**2-267*y+35),'elimination')
    verify(267**2-4*510*35 == -111, 'first discriminant')
    zero(k.subs(p,3)-(80-312*y)-30*(3*y*y+7*y-2),'terminal sign')
    verify(3*Q(9,35)**2+7*Q(9,35)-2<0 and 80-312*Q(9,35)<-Q(1,16),'tail bound')
    zero(k.subs(y,s.Rational(1,4))-(4-p)/8,'lower test')
    zero(T.subs(y,s.Rational(1,3))-4*p/9,'upper test')
    x = 4*y-1
    r = 16470*x**5+46134*x**4+42801*x**3+12743*x**2-1795*x+71
    zero(4096*(A*A*M).subs(p,(18*y-5-s.Rational(1,16))/A)-9*r, 'shifted test')
    verify(1795**2-4*12743*71 == -396987,'second discriminant')


def branches():
    q,f,df,ddf,R = s.symbols('q f n m R')
    deriv = lambda g: (g.diff(q)+df*g.diff(f)+ddf*g.diff(df)+R*q/f*g.diff(R))
    D = (2*(R-1)*f-q**2)/q**3
    b = 3*f-q*df-q*q
    j = 3*f*(ddf+1)-2*df**2-q*df+q**2
    zero(q**4*deriv(D)-(3*q*q-2*b*(R-1)),'D derivative')
    zero(f*q*deriv(D)-(df+q-b*D),'D equation')
    zero(b**2*deriv((df+q)/b)-j,'J as numerator')
    # Independent exponentiation of the Taylor series at the turning point.
    z = s.Symbol('z')
    ft = f+df*z+ddf*z*z/2
    logR = s.integrate((z/ft).series(z,0,4).removeO(),z)
    Rm = (logR+logR**2/2).series(z,0,5).removeO()
    Dt = s.expand(2*Rm*ft-z*z)
    zero(Dt.coeff(z,2),'second order cancellation')
    zero(Dt.coeff(z,3)-df/(3*f),'circular D')
    zero(Dt.coeff(z,4)-j.subs(q,0)/(12*f*f),'circular derivative')
    u,H = s.symbols('u H',positive=True)
    W = s.sqrt(1-u/H)/q
    val = 2*H*s.sqrt(1-u/H)*(W.diff(u)-W.diff(q)*f/(q*u))
    zero(val-D.subs(R,H/u),'branch difference')
    a,c = s.symbols('a c',positive=True)
    w = 1/(c/a**2+(1-c))
    zero(a*w.diff(a)-2*w*w*c/a**2,'harmonic derivative')
    zero(a*w.diff(a)-2*w*(1-w*(1-c)),'harmonic derivative variant')
    zero((w/(1+z*z)).subs(c,1/(1+z*z))-a*a/(1+a*a*z**2),'mean change of variables')


def quantitative():
    slopes = []
    for lo,neg,pos,vmin,cap,ml,mh,j in [
        (Q(5,16),Q(1,4),Q(1,4),Q(2,3),Q(2),Q(2),Q(4),Q(3,128)),
        (Q(1,2),Q(3,4),Q(0),Q(4,3),Q(9,4),Q(3,2),Q(3),Q(1,27)),
    ]:
        verify(ml <= 3-neg/lo and 3+pos/lo <= mh, 'transport exponents')
        verify(9*vmin/(64*cap**2) >= j, 'transport forcing')
        slopes.append(ml*j/(1+mh))
    verify(slopes == [Q(3,320),Q(1,72)],'branch slopes')
    verify(sum(slopes)/4 == Q(67,11520) > Q(1,180),'uniform twist')


def circular():
    # The interval uses the global residual argument in Momentum-Scott.
    lo,hi = root_bracket(majorana()[0])
    m = 1937678397227777003
    a,b = 2*B**3-12*hi**3, 2*B**3-12*lo**3
    verify(0<a<b and m*m*b < 2*10**36*B**3 < (m+1)**2*a,'circular rotation number')
    verify(3*m > 5*10**18 and m+1<2*10**18,'first resonance')
    print('PASS circular ratio in', (m,m+1), 'times 10^-18')


if __name__ == '__main__':
    flow()
    branches()
    quantitative()
    print('PASS two crossing polynomials, branch derivative, Abel mean and 67/11520')
    circular()
