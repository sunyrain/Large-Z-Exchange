"""Midpoint test with a nonuniform reparameterization of every orbit."""
from orbit import *

class TimeChange:
    def __init__(self,z,a):
        self.z=z
        self.a=a

    def map(self,u):
        return u+self.a*.5*np.sin(2*u)

    def counter(self,u,w):
        h,j,k,H,dlogk,dlogh=self.z.local(self.map(u))
        b=1+self.a*np.cos(2*u)
        dlogh=dlogh*b-2*self.a*np.sin(2*u)/b
        dlogk=dlogk*b
        h=h*b
        A0=2*(w@(1/(k*h)))
        A2=2*(w@(h*H/(24*k)))
        C=2*w@(((dlogk-dlogh)*dlogh)/(12*k*h) + h*H/(12*k)*np.log(h))
        return A0,A2,C

    def pairs(self,c,ws):
        z=self.z
        u0=c[:,None]-.5*ws[None,:]
        v0=c[:,None]+.5*ws[None,:]
        u=self.map(u0)
        v=self.map(v0)
        # Change of the two coordinates independently.
        r1=np.exp(z.mid-z.d*np.cos(u))
        r2=np.exp(z.mid-z.d*np.cos(v))
        delta=z.phase(v)-z.phase(u)
        a=z.interp(abs(u))[...,0]*(1+self.a*np.cos(2*u0))
        b=z.interp(np.minimum(v,2*pi-v))[...,0]*(1+self.a*np.cos(2*v0))
        scale=a*b/np.sqrt(r1*r2)
        return scale,delta[...,0],delta[...,1],(r1-r2)/np.sqrt(r1*r2)

if __name__=='__main__':
    tf=TF()
    for f in [.001,.01,.1,.3,.5,.8,.95,.999]:
        z=Orbit(tf,f,12288)
        print('%7g'%f,*['%.10f'%(z.eta*central(TimeChange(z,a),144,120)) for a in (0.,.35,-.4)])
