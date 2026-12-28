"""Deterministic algebra checks for The Full Five-Electron Ground Term.
Run with python -I -B check_rank.py. No empirical or external data.
These identities do not check the analytic estimates in the manuscript.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import product

getcontext().prec = 75


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


class Jet:
    """Value, Cartesian gradient and Cartesian Laplacian of one scalar."""
    def __init__(self, v, g=(0,0,0), l=0):
        self.v = D(v)
        self.g = tuple(D(i) for i in g)
        self.l = D(l)
    def __add__(self, y):
        if not isinstance(y,Jet):
            y = Jet(y)
        return Jet(self.v+y.v, [i+j for i,j in zip(self.g,y.g)], self.l+y.l)
    __radd__ = __add__
    def __neg__(self):
        return Jet(-self.v, [-i for i in self.g], -self.l)
    def __sub__(self, y):
        return self+(-y)
    def __rsub__(self, y):
        return (-self)+y
    def __mul__(self, y):
        if not isinstance(y,Jet):
            y = Jet(y)
        return Jet(self.v*y.v, [i*y.v+j*self.v for i,j in zip(self.g,y.g)],
                   self.l*y.v+self.v*y.l+2*dot(self.g,y.g))
    __rmul__ = __mul__
    def __pow__(self, p):
        p=D(p)
        v=self.v**p
        a=p*v/self.v
        return Jet(v,[i*a for i in self.g],
                   self.l*a+a*(p-1)*dot(self.g,self.g)/self.v)
    def __truediv__(self, y):
        return self*(y**-1 if isinstance(y, Jet) else D(1)/D(y))
    def exp(self):
        v=self.v.exp()
        return Jet(v, [v*i for i in self.g], v*(self.l+dot(self.g,self.g)))


def coords(x):
    return [Jet(v,[int(i==j) for j in range(3)]) for i,v in enumerate(x)]


def close(x, y):
    assert abs(x-y) <= D("1e-50")*max(D(1),abs(x),abs(y)), (x,y)


def angles():
    p=D(1)/3
    count=0
    signs={}
    for sr,ar,R,y,z in product(
            ["0","1e-28","1e-13"],
            ["equal","1e-8","0.32","half"],
            [100,1000,25000,500000],
            ["1e-9","0.02","0.41","0.79"],
            ["near","2e-5","0.007","0.4"]):
        s=D(sr)
        a=s if ar=="equal" else ((1-s)/2 if ar=="half" else D(ar))
        b=1-s-a
        r=D(R)
        y=D(y)
        z=400*(s.sqrt()+r**-4) if z=="near" else D(z)
        alpha=(1-y*y-z*z).sqrt()
        X=coords([r*alpha,r*y,r*z])
        rad=sum(u*u for u in X)**D("0.5")
        zz=((a-s)*X[1]*X[1]+(b-s)*X[2]*X[2])**D("0.5")
        arad=X[0]/rad
        # A=exp(R-r) normalizes A to one at the test point.
        A=(R-rad).exp()
        B=A*(rad**-8)
        m=(1-s)*B+s*A+(A-B)*(zz/rad)**2
        F=1+rad**D("-0.5")
        K=10
        t4=(K*rad**-3/zz)**p
        t0=(K*s.sqrt()*rad/zz)**p if s else Jet(0)
        h=1-t4-t0
        assert h.v>0
        W=arad*F*h
        def L(f):
            return f.l+dot(f.g,m.g)/m.v
        radial=dot(m.g,[alpha,y,z])/m.v
        eta=(1-r**-8)*zz.v**2/(r*r*m.v)
        q=((a-s)**2*y*y+(b-s)**2*z*z)*r*r/zz.v**2
        tau=a+b-2*s
        assert eta>=D(7)/8 and q<=tau+D('1e-55')
        la=-2*(1+eta)*alpha/(r*r)
        close(la,L(arad))
        lh=D(0)
        for j,t in [(4,t4),(0,t0)]:
            v=p*t.v*((tau+(2*eta-2-p)*q)/zz.v**2
                     +(j-1-2*eta-p*(j*j-1))/(r*r)+j*radial/r)
            close(v,-L(t))
            lh+=v
        lf=-D("0.25")*r**D("-2.5")-D("0.5")*r**D("-1.5")*radial
        close(lf,L(F))
        mixed=-2*F.v*p*alpha*(t0.v+t4.v)/(r*r)-4*alpha*p*t4.v*r**D("-2.5")
        expanded=F.v*h.v*la+alpha*(h.v*lf+F.v*lh)+mixed
        close(expanded,L(W))
        # This last sign is a property of the examples only.
        positive=expanded>0
        signs.setdefault(R,[0,0])[int(positive)]+=1
        if R>=1000:
            assert positive
        count+=1
    print("Cartesian drift, radial/side formulas, mixed derivatives:",count)
    print("Model: radius, nonpositive, positive",[(r,*n) for r,n in sorted(signs.items())])


def tangential():
    """Degree-zero homogeneous extensions for the commutator.
    For Y=omega*h the projection of its Euclidean Laplacian tests
    [minus Laplacian,T]Y since T*Y vanishes identically.
    """
    count=0
    for x in product([-3,-1,2,4],repeat=3):
        X=coords(x)
        rad=sum(u*u for u in X)**D("0.5")
        w=[u/rad for u in X]
        n=[u.v for u in w]
        for h in [Jet(1),w[1],3*w[0]-2*w[2],w[0]*w[1]**2]:
            lap=[(h*u).l*rad.v*rad.v for u in w]
            for i in range(3):
                close(lap[i]-n[i]*dot(n,lap),2*rad.v*h.g[i])
            count+=1
    print("Tangential commutator on the two-sphere:",count)


def commutator():
    """Exact noncommuting finite matrices at an occupied edge.
    h is diagonal, G is a reflected fractional occupation matrix.
    Check both signs and the product of the two CS factors.
    """
    n=7
    count=0
    idx=range(n)
    for t in range(1,65):
        z=[Q(((i+3)*t+i*i)%11-5) for i in idx]
        O=[[int(i==j)-2*z[i]*z[j]/dot(z,z) for j in idx] for i in idx]
        l=[Q(-3),Q(-1),Q(0),Q(0),Q(0),Q(1),Q(2)]
        w=[Q(1),Q(1),Q(1,2),Q(1,3),Q(2,5),Q(0),Q(0)]
        X=[[Q((i-j)*(i+j+t),13) for j in idx] for i in idx]
        G=[[sum(O[i][k]*w[k]*O[j][k] for k in idx) for j in idx] for i in idx]
        excess=sum(l[i]*(G[i][i]-int(l[i]<0)) for i in idx)
        assert excess==sum(max(l[i],0)*G[i][i]+max(-l[i],0)*(1-G[i][i]) for i in idx)
        direct=sum(w[k]*l[i]*O[i][k]*dot(X[i],c) for k,c in enumerate(zip(*O)) for i in idx)
        term=sum(max(l[i],0)*X[i][j]*G[j][i] for i in idx for j in idx)
        holes=sum(max(-l[i],0)*X[j][i]*(int(j==i)-G[j][i]) for i in idx for j in idx)
        assert direct==term-holes
        bound=sum(w[k]*max(l[i],0)*dot(X[i],c)**2 for k,c in enumerate(zip(*O)) for i in idx)
        bound+=sum(max(-l[i],0)*X[j][i]**2 for i in idx for j in idx)
        assert direct**2<=excess*bound
        count+=1
    print("Signed commutator and energy defect (exact rational matrices):",count)


def scales():
    # Base-two powers for s=2^(-m), a=2^(-j).
    # The calculation suppresses all fixed multiplicative constants.
    count=0
    for m in [11,23,47,101]:
        for j in range(2,m+1):
            logM=Q(m+j,3)
            logv0=-Q(5*m,8)+Q(j,2)
            logH=Q(3*m,4)
            assert logH+Q(2,3)*logv0==logM
            assert -Q(5*m,8)<=logv0<=-Q(m,8)
            for k in range(10):
                logr=Q(m,8)+k
                logv=3*logr-m+Q(j,2)
                logP=m-2*logr
                assert logP+Q(2,3)*logv==logM
                for nu in (0,Q(2,3),Q(1),Q(3),Q(11,2)):
                    logK=Q(m,8)*(6-nu)
                    assert logP-nu*logr==logK-(2+nu)*k
                    width=(m-logM)/(2+nu)-logM/(6-nu)
                    assert width==(logK-logM)*(Q(1)/(2+nu)+Q(1)/(6-nu))
                    count+=1
    print("Unweighted and weighted powers (exact rational exponents):",count)


if __name__=="__main__":
    angles()
    tangential()
    commutator()
    scales()
    print("PASS. Identity tests only. No physical charge threshold is inferred.")
