"""Conversion between the angular momentum and spatial Coulomb cutoffs."""
from math import pi, log
import numpy as np
from scipy.special import roots_legendre


def gauss(n,a=0.,b=1.):
    t,w=roots_legendre(n)
    return (a+b)/2+((b-a)/2)*t,w*((b-a)/2)


def boundary(n=48, power=4):
    # m=1-z^p. Keep 1-m separately near the singular point u=2.
    z,w=gauss(n)
    d=z**power
    m=1-d
    mu=w*power*z**(power-1)
    B=5*(1-3*m*m)/96
    A=np.log(2*d*(1+m))
    m=m[:,None]; d=d[:,None]
    def g(u):
        Dp=(1+u/2)**2-d*u
        Dm=(1-u/2)**2+d*u
        hp=((1+u)**2-2*d*u)/((1+u+u*u/3-d*u)**2*np.sqrt(Dp))
        hm=((1-u)**2+2*d*u)/((1-u+u*u/3+d*u)**2*np.sqrt(Dm))
        return (hp+hm)/(4*u**3)
    # Taylor expansion in the first eighth from the generating function.
    # 1/(1+m u+u^2/3)^2 = sum D_j u^j
    D={-1:0.,0:1.}
    S={-1:0.,0:1.}
    b=[np.ones_like(m)]
    T=np.zeros_like(m)
    for j in range(1,33):
        D[j]=-((j+1)*m*D[j-1]+(j+2)/3*D[j-2])/j
        S[j]=-((j-.5)*m*S[j-1]+(j-1)*S[j-2]/4)/j
        b.append(sum(S[i]*D[j-i] for i in range(j+1)))
        if j>=4 and j%2==0:
            T+=(b[j]+2*m*b[j-1]+b[j-2])*.5*(.125**(j-2))/(j-2)
    assert np.max(abs((b[2]+2*m*b[1]+b[0])[:,0]/4-B))<2e-15
    v,w=gauss(n,.125,1.)
    F=T[:,0]+(g(v)-.5/v**3-2*B[:,None]/v)@w
    v,w=gauss(n)
    for sign in [-1,1]:
        F+=g(2+sign*v**power)@(w*power*v**(power-1))
    v,w=gauss(n,0,1/3)
    F+=g(1/v)@(w/(v*v))
    m=m[:,0]
    F+=-.25-.5*m*m+1/6+2*B*log(2)
    C=(2/pi**2)*(mu@(F*A-1.5*B*A*A-B*A*log(2)))
    return mu@F, mu@(F-3*B*A), C


if __name__=='__main__':
    print('targets',7/48,1/24)
    for p in (3,4,5):
        for n in (24,48,96,192):
            print(p,n,*boundary(n,p))
