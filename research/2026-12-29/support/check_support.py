"""Finite checks for How many determinants attain the atomic minimum?
Python 3.10+, standard library. The two outputs are regenerated in this directory.
"""
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent
LOG = []
def record(*items):
    LOG.append(" ".join(map(str,items)))

# Spatial modes are core, s, p_x, p_y, p_z. Even spin-mode indices are up.
DATA = (Q(5,8), Q(17,81), Q(16,729), Q(59,243), Q(112,6561),
        Q(77,512), Q(83,512), Q(15,512), Q(447,2560), Q(27,2560))
STATES = list(combinations(range(2,10),3))
assert len(STATES)==56

def parameters(data):
    cc,cs,sc,cp,pc,ss,sp,u,j,v = data
    ls,lp = 2*cs-sc,2*cp-pc
    return (cc+2*ls+lp+ss+2*sp-u,cc+ls+2*lp+2*(sp-u)+j-v,
            cc+3*lp+3*(j-v),u,v)

def integral_matrix(data):
    """Signed spectator minors with antisymmetrized integrals, both core spins present."""
    cc,cs,sc,cp,pc,ss,sp,u,j,v = data
    direct={(0,0):cc,(0,1):cs,(0,2):cp,(1,1):ss,(1,2):sp,(2,2):j}
    exch={(0,1):sc,(0,2):pc,(1,2):u,(2,2):v}
    def integral(a,b,c,d):
        if (a-b)%2 or (c-d)%2:
            return 0
        a,b,c,d = (k//2 for k in (a,b,c,d))
        if a==b and c==d:
            typ=tuple(sorted((min(2,a),min(2,c))))
            return direct[typ]+2*v*(a==c and a>=2)
        if (a==c and b==d) or (a==d and b==c):
            return exch[tuple(sorted((min(2,a),min(2,b))))]
        return 0
    minors={}
    for col,b in enumerate(STATES):
        x=(0,1)+b
        for i,k in combinations(range(5),2):
            z=tuple(y for t,y in enumerate(x) if t!=i and t!=k)
            minors.setdefault(z,[]).append((col,x[i],x[k],(-1)**(i+k)))
    result=[[0]*56 for _ in STATES]
    for vec in minors.values():
        for (r,a,c,s),(k,b,d,t) in product(vec, repeat=2):
            result[r][k] += s*t*(integral(a,b,c,d)-integral(a,d,c,b))
    return result

def sector_matrix(data):
    """Slot spin swaps and paired labels. No core modes or spectator minors."""
    a,h,h3,u,v=parameters(data)
    result=[[0]*56 for _ in STATES]
    index={b:i for i,b in enumerate(STATES)}
    for col,b in enumerate(STATES):
        ns=sum(k<4 for k in b)
        result[col][col]+=(h3,h,a)[ns]
        if ns!=2:
            for i,k in combinations(range(3),2):
                wt = u if b[i]<4 else v
                if (b[i]-b[k])%2==0:
                    continue
                result[col][col]+=wt
                z=list(b)
                z[i]^=1
                z[k]^=1
                if len(set(z))==3:
                    # With different spatial labels order is unchanged.
                    # Within one label the two modes reverse order.
                    orient=-1 if b[i]//2==b[k]//2 else 1
                    result[index[tuple(sorted(z))]][col]-=orient*wt
        for m in range(1,5):
            if 2*m in b and 2*m+1 in b:
                r=next(t for t in b if t//2!=m)
                for k in range(1,5):
                    if r//2==k or m==k==1:
                        continue
                    z=tuple(sorted((r,2*k,2*k+1)))
                    result[index[z]][col]+=u if min(k,m)==1 else v
    return result

def matrices():
    for data in [DATA]+[tuple(int(i==j) for i in range(10)) for j in range(10)]:
        left=integral_matrix(data)
        assert left==sector_matrix(data)
        assert all(left[i][j]==left[j][i] for i,j in product(range(56),repeat=2))
    assert parameters(DATA)==(Q(1960489,839808),Q(2006759,839808),Q(706213,279936),Q(15,512),Q(27,2560))
    record("Exact full-core and active-sector checks: 11 x 3136 entries, all equal.")
    record("Includes one independent direction for each of the ten radial inputs.")

# Integer intervals. Every displayed noninteger operation rounds outwards.
N=10**40
def ceiling(n,d):
    return -((-n)//d)
def interval(lo,hi):
    assert lo<=hi
    a=I.__new__(I)
    a.lo,a.hi=lo,hi
    return a
class I:
    def __init__(self,x):
        if isinstance(x,I):
            self.lo,self.hi=x.lo,x.hi
        else:
            y=Q(x)*N
            self.lo=y.numerator//y.denominator
            self.hi=ceiling(y.numerator,y.denominator)
    def __neg__(self):
        return interval(-self.hi,-self.lo)
    def __add__(self,other):
        z=I(other)
        return interval(self.lo+z.lo,self.hi+z.hi)
    __radd__=__add__
    def __sub__(self,other):
        return self+(-I(other))
    def __rsub__(self,other):
        return I(other)-self
    def __mul__(self,other):
        z=I(other)
        p=(self.lo*z.lo,self.hi*z.lo,self.lo*z.hi,self.hi*z.hi)
        return interval(min(p)//N,ceiling(max(p),N))
    __rmul__=__mul__
    def __truediv__(self,other):
        z=I(other)
        assert z.lo>0
        return interval(self.lo*N//(z.hi if self.lo>=0 else z.lo),ceiling(self.hi*N,z.lo if self.hi>=0 else z.hi))
    def __rtruediv__(self,x):
        return I(x)/self
    def __gt__(self,x):
        return self.lo>I(x).hi
    def __lt__(self,x):
        return self.hi<I(x).lo
    def show(self,digits=16):
        unit=10**digits
        def fmt(z):
            return ("-" if z<0 else "")+str(abs(z)//unit)+"."+str(abs(z)%unit).zfill(digits)
        return "["+fmt(self.lo*unit//N)+","+fmt(ceiling(self.hi*unit,N))+"]"
def sqrt(x):
    y=I(x)
    assert y.lo>=0
    lo,hi=isqrt(y.lo*N),isqrt(y.hi*N)
    return interval(lo,hi+1)
def hull(a,b):
    return interval(I(a).lo,I(b).hi)
root=sqrt(733174301809)
c2=2*(root-809747)*(root-809747)/(393660**2)
q0=2*c2/(1+c2)
ref=(*map(I,parameters(DATA)),q0)
BRACKETS=[("C",".013024",".013036"),("R",".012849",".012862"),("L",".006491",".006510")]

def values(data,name,z):
    a,h,h3,u,v,q=data
    c,w=h3+a-2*h,u+v
    alpha,beta,k,m={"C":(0,w,3,1),"R":(0,w,4,1),"L":(w,2*u,4,2)}[name]
    L=c+k*v+2*z
    b=m*u-sqrt((z+alpha)*(z+beta))
    assert 0 < 2*b < L
    t=2*b/(L+sqrt(L*L-4*b*b))
    r=sqrt((z+alpha)/(z+beta))
    mu=b*t
    d=z-mu
    x,y=t*r/(1+t*r),t/(r+t)
    assert 0<r<1 and 0<t<1 and 0<mu and 0<d and 0<x<y<1
    return x+y-q,d,mu,x,y

def margins(data):
    a,h,h3,u,v,q=data
    c,w=h3+a-2*h,u+v
    assert 0<q<I(1)/3 and u>v>0 and c>2*v
    gamma=q/2
    xi=(h3+5*v-a-sqrt(2)*u*(1-2*gamma)/sqrt(gamma*(1-gamma)))/2
    assert h3-2*xi>a and h-xi>a
    for name,lo,hi in BRACKETS:
        low,high=values(data,name,I(lo))[0],values(data,name,I(hi))[0]
        assert low>0 and high<0,(name,low.show(),high.show())
        _,d,mu,x,y=values(data,name,hull(lo,hi))
        record("Uniform endpoints",name,low.show(8),high.show(8))
        if name=="L":
            continue
        assert d>I(".01277") and mu>I(".000067") and c+2*d>I(".10365")
        R,T,S=I(".65"),I(".82"),I(".066")
        assert d+u*T*T/(1+T*T)+v/2>sqrt(u*u+v*v/4)
        assert v*T/(1-T*T)<u
        k=u-sqrt((c+2*d)*mu)
        assert d+(d+w)*R*R-2*k*R>0 and (d+w)*R>k
        ratio=(2*u-2*sqrt(d*(d+w)))/(c+2*d)
        assert ratio<S
        assert (1-R*R)/R>I(".888")
        assert (u/v)*(1-R*R)/(1+R*R)-1-S/2>I(".09")
        det=(I(".888")-4*S)*(u/v-R-5*S)-(R+3*S)*(R+3*S)
        assert I(".888")-4*S>0 and det>0
        record(name,"p/(A B0) upper-bound expression",ratio.show(8),"defect determinant",det.show(8))

def roots():
    a,h,h3,u,v,q=ref
    gamma=q/2
    es=(1-gamma)*a+gamma*(h3+5*v)-2*u*sqrt(2*gamma*(1-gamma))
    exact=(16493659-root)/6718464
    assert es.lo<=exact.lo<=exact.hi<=es.hi and es.hi-es.lo<10**8
    record("Reference q",q.show(),"successive energy",es.show())
    prev=I(0)
    for name,left,right in BRACKETS:
        lo,hi=Q(left),Q(right)
        for _ in range(60):
            mid=(lo+hi)/2
            val=values(ref,name,I(mid))[0]
            if val>0:
                lo=mid
            else:
                assert val<0
                hi=mid
        z=hull(lo,hi)
        diff,d,mu,x,y=values(ref,name,z)
        assert diff.lo<=0<=diff.hi
        penalty=a+(h-a-d)*q-mu-es
        assert penalty>prev and penalty.hi-penalty.lo<10**20
        prev=penalty
        record(name,"z",z.show(),"x",x.show(),"y",y.show(),"penalty",penalty.show())

def supports():
    # Exact algebra with a rational nearby q in the uniform box.
    q=Q("0.0543167")
    assert q0-I(".000001")<q<q0+I(".000001")
    g=q/2
    h=g/(1-g)
    cases=[("rank-one",(Q(1),Q(0),Q(0))),("rank-two",(Q(1,2),Q(1,2),Q(0))),
           ("spherical",(Q(1,3),)*3),("one-boundary",(1-2*h,h,h)),
           ("lower-boundary",((1-h)/2,(1-h)/2,h)),
           ("middle-boundary",(1-h,h,Q(0)))]
    def test(d):
        assert all(x>=0 for x in d) and sum(d)==1
        p=tuple(sorted((g+(1-g)*x for x in d), reverse=True))
        hi,mid,lo=p
        assert hi<=1 and lo>=g and sum(p)==1+q
        cr=2 if lo<=q else 3
        if cr==2:
            b1=hi*(1-hi)*(hi-q)/(hi-lo)
            b3=lo*(1-lo)*(lo-q)/(lo-hi)
            assert b1>=0 and b3>=0
            for t in (-1,0,1,2):
                assert (t-hi)*(t-lo)*(t-mid)-b1*(t-lo)-b3*(t-hi)==t*(t-1)*(t-q)
        cl=2 if q in p else 3
        if cl==2:
            assert sum(p)-q==1
        else:
            i,j=next((i,j) for i,j in combinations(range(3),2) if (p[i]-q)*(p[j]-q)>0)
            a=p[3-i-j]
            b=(p[i]+a-1)/(q+a-1)
            assert 0<b<1 and 0<=a<=1
            w0=b/(1+b)
            w1=1/(2*(1+b))
            assert w0+2*w1==1 and w0-2*b*w1==0
            assert w0+2*w1*b*b==b and 2*w1*(1-b*b)==1-b
            assert 1-a+(q+a-1)*b==p[i] and 1-a+(q+a-1)*(1-b)==p[j]
        return (sum(x>0 for x in d),cr,cl)
    with (ROOT/"support.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(("case","q","d1","d2","d3","C","R","L"))
        for label,d in cases:
            w.writerow((label,q,*d,*test(d)))
    grid=120
    count=0
    for i in range(grid+1):
        for j in range(grid+1-i):
            test((Q(i,grid),Q(j,grid),Q(grid-i-j,grid)))
            count+=1
    record("Exact support identities at rational q",q,"checked for",count,"grid points and",len(cases),"named cases.")

if __name__=="__main__":
    matrices()
    record("Outward integer intervals at scale 10^40. Six independent absolute radii 10^-6.")
    eps=hull("-.000001",".000001")
    margins(tuple(x+eps for x in ref))
    roots()
    supports()
    record("PASS. Finite tests do not certify the continuum arguments or the input spectral theorems.")
    report="\n".join(LOG)+"\n"
    (ROOT/"support.log").write_text(report,encoding="utf-8",newline="\n")
    print(report,end="")
