"""Midpoint integration of radial Thomas--Fermi orbits."""
from math import pi, log, sqrt
from functools import lru_cache
import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import roots_legendre, ellipkm1
from boundary import gauss


def screen(tol=5e-11,lo=-26.,hi=22.):
    c=8*sqrt(2)/(3*pi)
    def ode(s, u):
        y, p = u
        return np.vstack((p,p-p*p+c*np.exp(1.5*s+.5*y)))
    def ends(a,b):
        return [a[0]-a[1]+(2/3)*c*np.exp(1.5*lo),b[1]+3]
    s=np.linspace(lo,hi,880)
    q=np.exp(s)/(12/c)**(2/3)
    sol=solve_bvp(ode,ends,s,np.vstack((-3*np.log1p(q),-3*q/(1+q))),tol=tol,max_nodes=100000)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return c,sol.sol


class TF:
    def __init__(self, **kwargs):
        self.c,self.sol=screen(**kwargs)
        self.x0=brentq(lambda x:self.sol(x)[1]+1,-5.,5.)
        self.peak=np.exp(self.logU(self.x0))

    def entropy(self,n=60001):
        x=np.linspace(self.sol.x[0],self.sol.x[-1],n)
        y,p=self.sol(x)
        mass=self.c*np.exp(1.5*(y+x))
        total=simpson(mass,x=x)
        E=1.5*simpson(mass*(log(2)+y-x),x=x)
        return total,E,(3-np.euler_gamma-log(2)-(2/3)*E)/(9*pi*pi)

    def logU(self,x):
        return x+self.sol(x)[0]+log(2)

    def series(self,x,n=16):
        # coefficients p and d along the logarithmic radius
        y,p0=self.sol(x)
        p=[p0]; d=[self.c*np.exp(1.5*x+.5*y)]
        for j in range(n):
            u=sum(p[i]*p[j-i] for i in range(j+1))
            v=sum(p[i]*d[j-i] for i in range(j+1))
            p.append((p[j]-u+d[j])/(j+1))
            d.append((1.5*d[j]+.5*v)/(j+1))
        p[0]+=1
        return np.array(p)/(1+np.arange(n+1))

    def turning(self,eta):
        a=log(eta)
        lo,hi=self.sol.x[0],self.sol.x[-1]
        def f(x):
            return self.logU(x)-a
        return (brentq(f,lo,self.x0,xtol=1e-14),
                brentq(f,self.x0,hi,xtol=1e-14))


class Orbit:
    def __init__(self,tf,frac,grid=6144):
        self.tf=tf
        eta=self.eta=frac*tf.peak
        self.ell=sqrt(eta)
        a,b=self.ends=tf.turning(eta)
        self.mid=(a+b)/2
        self.d=(b-a)/2
        self.ca,self.cb=tf.series(a),tf.series(b)
        u=np.linspace(0,pi,grid+1)
        h,j=self.local(u)[:2]
        self.interp=CubicSpline(u,np.stack((h,j),axis=1),bc_type='clamped')
        self.intp=self.interp.antiderivative()
        self.T,self.Omega=2*self.intp(pi)

    def local(self,u):
        d=self.d
        cs=np.cos(u)
        x=self.mid-d*cs
        # Evaluate the quotient at and near the turning points by
        # factoring out the distances in log radius.
        dt=d*np.sin(u)
        y,p=self.tf.sol(x)
        dalta=x+y+log(2./self.eta)
        a,b=self.ends
        m0=(x-a<.07)&(cs>=0)
        m1=(b-x<.07)&(cs<0)
        D=self.eta*np.expm1(dalta)
        dd=dt*dt
        with np.errstate(invalid='ignore',divide='ignore'):
            ratio=D/dd
        for m,ca,sign in [(m0,self.ca,1.),(m1,self.cb,-1.)]:
            dist=sign*2*d*np.sin((u[m] if sign>0 else pi-u[m])/2)**2
            z=np.polynomial.polynomial.polyval(dist,ca)
            delta=z*dist
            z*=np.expm1(delta)/np.where(delta!=0,delta,1.)
            z[delta==0]=ca[0]
            ratio[m]=self.eta*sign*z/(d*(1+sign*cs[m]))
            D[m]=ratio[m]*dd[m]
        if np.min(ratio)<=0:
            raise ArithmeticError('turns')
        v=1/np.sqrt(ratio)
        j=v*self.ell
        r=np.exp(x)
        h=v*r*r
        U=self.eta+D
        k=np.sqrt(U)/r
        M=(1-p)/2
        t=self.tf.c*np.exp(1.5*x+.5*y)
        Hrr=-2*M-t/2
        cos2=D/U
        H=(Hrr*cos2+M*(1-cos2))*U/(r**4)
        dlogk=-M*dt
        with np.errstate(divide='ignore',invalid='ignore'):
            dlogh=2*dt+d*cs/dt-.5*U*(1+p)*dt/D
        return h,j,k,H,dlogk,dlogh

    def counter(self,u,w):
        h,j,k,H,dlogk,dlogh=self.local(u)
        f0=1/(k*h)
        f2=h*H/(24*k)
        A0=2*(w@f0)
        A2=2*(w@f2)
        C=2*w@(f0*((dlogk-dlogh)*dlogh)/12 + 2*f2*np.log(h))
        return A0,A2,C

    def phase(self,u):
        # Values at -pi/2 <= u <= 3pi/2
        arg=np.where(u>pi,2*pi-u,abs(u))
        a=self.intp(arg)
        a[u<0]*=-1
        a[u>pi]=np.array([self.T,self.Omega])-a[u>pi]
        return a

    def pairs(self,c,ws):
        u=c[:,None]-.5*ws[None,:]
        v=c[:,None]+.5*ws[None,:]
        r1=np.exp(self.mid-self.d*np.cos(u))
        r2=np.exp(self.mid-self.d*np.cos(v))
        gap=2*self.d*np.sin(c[:,None])*np.sin(.5*ws[None,:])
        diff=2*np.sinh(gap/2)
        delta=self.phase(v)-self.phase(u)
        # Distances are sqrt(r1 r2) sqrt(diff^2+4 sin^2(angle/2)).
        scale=self.interp(abs(u))[...,0]*self.interp(np.minimum(v,2*pi-v))[...,0]/np.sqrt(r1*r2)
        return scale,delta[...,0],delta[...,1],diff


if __name__=='__main__':
    tf=TF()
    print('TF',tf.x0,tf.peak,tf.entropy())
    for f in (.0001,.001,.01,.05,.1,.2,.35,.5,.75,.95,.99,.9999):
        z=Orbit(tf,f)
        print('%g %9.5g %9.5g %11.5g %9.5f %9.5f %12.6g %12.6g %12.6g'%(
             f,*z.ends,z.T,z.Omega/(2*pi),z.phase(np.array([pi/2]))[0,1]/pi,*np.multiply(z.eta,z.counter(*gauss(120,0,pi)))))

def central(z,n=64,nw=None):
    if nw is None:
        nw=n
    c,wc=gauss(n,0,pi)
    s,ww=gauss(nw,0,pi*pi)
    ws=np.sqrt(s)
    a0,a2,C=z.counter(c,wc)
    scale,dt,theta,diff=z.pairs(c,ws)
    chord=np.sqrt(diff*diff+4*np.sin(theta/2)**2)
    # Integrate f(w)=w^3 G(w) in c first. Use v=w^2 for the finite part.
    F=(2*wc @ (scale/(dt*dt*chord)))*ws**3
    I=ww@((F-a0-a2*s)/(s*s))
    return I-a0/pi**2+2*a2*log(pi)+C

def ctotal(tf,order=10,n=88,grid=6144,report=False,extended=False):
    edges=[0,.01,.1,.5,1.,2.,4.,6.,8.,10.,12.,14.,16.,18.,20.,22.]
    if extended:
        edges.extend([24.,26.,28.])
    res=[]
    total=0.
    for a,b in zip(edges,edges[1:]):
        x,w=gauss(order,a,b)
        g=np.zeros_like(x)
        for j,v in enumerate(x):
            z=Orbit(tf,np.exp(-v),grid=grid)
            g[j]=z.eta*central(z,n=max(n,int(n*b/10)),nw=n)-1/3
        val=w@g
        total+=val
        res.append(val)
        if report:
            print('%6g %6g %15.9g %15.9g %15.9g %15.9g'%(a,b,g[0],g[-1],val,total/(4*pi*pi)),flush=True)
    return np.array(res)/(4*pi*pi)

def invtheta(z,y):
    if y<=0: return 0.
    if y>=z.Omega/2: return pi
    return brentq(lambda u:z.intp(u)[1]-y,0.,pi,xtol=1e-14)


@lru_cache(None)
def rule(n,power):
    t,w=gauss(n)
    # Cosine maps with optional extra concentration at both ends.
    for i in range(power):
        w=w*(pi/2)*np.sin(pi*t)
        t=np.sin((pi/2)*t)**2
    return t,w


def subrule(edges,n,power=0):
    t,w=rule(n,power)
    x=np.unique(edges)
    d=np.diff(x)
    return (x[:-1,None]+d[:,None]*t).ravel(),(d[:,None]*w).ravel()


def roots(z,target):
    knots = [0., pi]
    while target <= z.Omega:
        wa = 2*invtheta(z, target/2)
        wb = 2*(pi-invtheta(z, (z.Omega-target)/2))
        knots.extend([min(wa, pi), min(wb, pi)])
        target += 2*pi
    return sorted(knots)


def one_period(z,m,nc=44,nw=20,pc=1,pw=1,phi=None):
    if phi is None:
        phi=(m*z.Omega)%(2*pi)
    c,wc=subrule([0.,pi],nc,pc)
    vals=[]
    for s in [1,-1]:
        target=2*pi-phi if s>0 else phi
        e=roots(z,target)
        ws,ww=subrule(e,nw,pw)
        scale,dt,theta,diff=z.pairs(c,ws)
        chord=np.hypot(diff,2*np.sin((theta-target)*.5))
        if np.min(chord)==0:
            raise ArithmeticError("angular resonance")
        time=m*z.T+s*dt
        if m==1 and s==-1:
            # When an interval crosses the outer turn the complementary
            # elapsed time can be many orders of magnitude below T.
            cc,wws=np.nonzero(dt>0.92*z.T)
            v=c[cc]+ws[wws]/2
            u=c[cc]-ws[wws]/2
            if np.any(v<=pi) or np.any(u<=0):
                raise ArithmeticError("time split")
            time[cc,wws]=z.intp(2*pi-v)[:,0]+z.intp(u)[:,0]
        if not np.all(time>0):
            raise ArithmeticError('elapsed time')
        vals.append(4*wc@(scale/time**2/chord)@ww)
    return sum(vals)

def first_total(tf,order=12,n=32,grid=4096,report=False,pc=1,pw=2,extended=False):
    edges=[0,.05,.25,1.,2.,4.,6.,8.,10.,13.,16.,20.,24.]
    if extended:
        edges.extend([27.,30.])
    res=[]
    total=0.
    for a,b in zip(edges,edges[1:]):
        x,w=gauss(order,a,b)
        if a==0:
            w=2*w*x/b
            x=x*x/b
        g=np.zeros_like(x)
        for j,v in enumerate(x):
            z=Orbit(tf,np.exp(-v),grid=grid)
            g[j]=z.eta*one_period(z,1,2*n,n,pc,pw)
        val=w@g
        total+=val
        res.append(val)
        if report:
            print('%6g %6g %15.9g %15.9g %15.9g %15.9g'%(a,b,g[0],g[-1],val,total/(4*pi*pi)),flush=True)
    return np.array(res)/(4*pi*pi)

class Cuts:
    def __init__(self,tf,dx=.04,xmax=14):
        self.tf,self.xmax=tf,xmax
        x=np.linspace(0,xmax,round(xmax/dx)+1)
        y=[];a=[]
        for v in x:
            z=Orbit(tf,np.exp(-max(1.e-5,v)),384)
            y.append(z.Omega/(2*pi))
            a.append(z.intp(pi/2)[1]/pi)
        y[0]=4*y[1]-6*y[2]+4*y[3]-y[4]
        a[0]=np.polyval(np.polyfit(np.sqrt(x[1:10]),a[1:10],6),0)
        self.y=CubicSpline(x,y)
        self.a=CubicSpline(x,a)
        if np.any(np.diff(y)>=0) or np.any(self.y(np.linspace(0,xmax,8193),1)>=0):
            raise ArithmeticError("unresolved apsidal variation")

    def points(self,m,edges=False):
        # Resonant angles m*Omega, followed optionally by crossings
        # at half a turn of the auxiliary phase.
        knots=[0.,self.xmax]
        laws=[(m,0)]
        if edges:
            laws.extend([(m,1),(m,-1),(m+1,-1),(m-1,1)])
        for b,c in laws:
            def phi(x):
                return b*self.y(x)+c*self.a(x)
            for k in range(int(phi(self.xmax))+1,int(phi(0))+1):
                t=brentq(lambda t:phi(t)-k,0,self.xmax)
                if c==0:
                    # Refine interpolated resonances at the production grid.
                    for _ in range(2):
                        z=Orbit(self.tf,np.exp(-t),2048)
                        t-=(z.Omega/(2*pi)-k/b)/self.y(t,1)
                knots.append(t)
        return np.array(sorted(knots))


def integrate_period(cuts,m,order=10,n=16,grid=1536,with_edges=False,pc=1,pw=2):
    knots=cuts.points(m,with_edges)
    # Keep a few non-resonant panels even on the first laps.
    coarse=[.125,.5,1.5,3.,5.,8.,11.]
    knots=np.unique(np.r_[knots,[e for e in coarse if e<cuts.xmax and np.min(abs(knots-e))>.2*e]])
    x,w=subrule(knots,order,1)
    vals=[]
    for v in x:
        z=Orbit(cuts.tf,np.exp(-v),grid=grid)
        vals.append(z.eta*one_period(z,m,2*n,n,pc,pw))
    return w@vals/(4*pi*pi)


def windings(tf,start,end,order,n,grid=2048,edges=False,pc=1,pw=2,xmax=14.):
    import time
    cuts=Cuts(tf,xmax=xmax)
    out=[]
    st=time.time()
    for m in range(start,end+1):
        val=integrate_period(cuts,m,order,n,grid,edges,pc,pw)
        out.append(val)
        print('%4d %14.10f %14.10f %14.10f %8.2f'%(m,val,val*m*m,sum(out),time.time()-st),flush=True)
    return np.array(out)

def average(z,n):
    # Average of the limiting return integrand over the angle mod 2*pi.
    # Two signs, two radial branches on each copy and the triangular domain.
    t,w=rule(n,1)
    u=pi*t
    v=u[:,None]*t
    r=np.exp(z.mid-z.d*np.cos(u))
    r2=np.exp(z.mid-z.d*np.cos(v))
    h=z.interp(u)[:,0]/z.T
    h2=z.interp(v)[...,0]/z.T
    rel=np.tanh(z.d*np.sin((u[:,None]+v)/2)*np.sin((u[:,None]-v)/2))
    K=(2/pi)*ellipkm1(rel*rel)/(r[:,None]+r2)
    return 16*pi*(h*w*u)@(h2*K)@w


def atotal(tf,order=12,n=48,grid=2048):
    x,w=subrule([0.,.1,1.,2.5,5.,8.,12.,18.],order,1)
    result=0.
    for t,a in zip(x,w):
        z=Orbit(tf,np.exp(-t),grid)
        result+=a*z.eta*average(z,n)
    return result/(4*pi*pi)
