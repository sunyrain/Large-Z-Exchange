"""A uniform response formula for the determinant penalty.
Independent finite arithmetic. No input files or third-party dependencies.
"""
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT=Path(__file__).resolve().parent
log=[]
rows=[]
def record(*args):
    log.append(" ".join(map(str,args)))

# Every displayed noninteger operation rounds outwards.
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

a,h,c,u,v=map(I,[Q(1960489,839808),Q(2006759,839808),Q(5,64),Q(15,512),Q(27,2560)])
w=u+v
gamma=q0/2
ec=(16493659-root)/6718464
cp=I(Q(5144837,2099520))
nu=(sqrt((2*(cp-ec)+v)*(2*(cp-ec)+v)-8*v*v)-v)/2
def calib(z):
    K=c+3*v+2*z
    b=u-sqrt(z*(z+w))
    assert 0<2*b<K
    t=2*b/(K+sqrt(K*K-4*b*b))
    r=sqrt(z/(z+w))
    assert 0<t<1 and 0<r<1
    x=t*r/(1+t*r)
    y=t/(r+t)
    return x+y-q0,x,y,b*t
lo,hi=Q(".0130298"),Q(".0130299")
assert calib(I(lo))[0]>0 and calib(I(hi))[0]<0
for _ in range(66):
    mid=(lo+hi)/2
    val=calib(I(mid))[0]
    if val>0:
        lo=mid
    else:
        assert val<0
        hi=mid
z=hull(lo,hi)
gap,x,y,mu=calib(z)
assert gap.lo<=0<=gap.hi and 0<x<y<1
d=z-mu
s=h-a-d
p=x*y
A,B=sqrt((1-x)*y),sqrt(x*(1-y))
chi=x*(2-y)/4
kap=a+q0*s-mu-ec
T1=z+u+3*v
D1=c+d+v-u
def aux(t):
    return (1-t)*mu+t*(z+u+2*v)
A1,B1,C1=T1+x*D1,aux(y),2*u*B+v*A
trial=(A1-B1+sqrt((A1+B1)*(A1+B1)-4*C1*C1))/2
xi=C1/(B1+trial)
schur=y*D1-(u*A+v*B)*(u*A+v*B)/(aux(x)+T1)-v*v*x/(v*x+T1)

def close(a,b,kind):
    err=I(a)-I(b)
    assert err.lo<=0<=err.hi and err.hi-err.lo<10**21,(kind,err.show(25))

def bounds():
    assert I(".0091426791713249")<kap<I(".0091426791713250")
    assert I(".12208555286274")<nu<I(".12208555286275")
    assert I(".073888185007")<trial<I(".073888185008")<I(".073967304247")<T1
    assert 0<xi<1 and schur>I(".0024")
    close(A1+B1*xi*xi-2*C1*xi,trial*(1-xi*xi),"generalized eigenvalue")
    T=I(".001")
    ct=c+2*d-T
    r=I(".82")
    assert d>T and ct>0 and v*r/(1-r*r)<u
    assert d-T+u*r*r/(1+r*r)+v/2-sqrt(u*u+v*v/4)+2*sqrt(ct*mu)*r/(1+r*r)>0
    m,n,t=I(".337"),I(".672"),I(".081")
    def quad(r):
        return d-T+(d+w)*r*r-2*(u-sqrt(ct*mu))*r
    assert quad(m)>0 and quad(n)>0
    assert (d+w)*m<u-sqrt(ct*mu)<(d+w)*n
    assert (2*u-2*sqrt((d-T)*(d+w)))/ct<t
    u0=1/n-n-I(".4")
    det=u0*(u/v-n-3*t-I(".4"))-(n+t)*(n+t)
    assert u0>0 and det>0
    assert 2*t*n+t/(m+t)<I(".35")
    assert all(2*r+1/r+3*t<I("3.90") for r in (m,n))
    assert (1-n*n)/(1+n*t)>I(".51")
    assert w*I(".51")/4>T and I(".4")*v/I("3.9")>T
    record("Outward arithmetic at 10^-40, 66 bisections. Localized spin and boundary checks passed.")
    for name,b in [("gamma",gamma),("z",z),("x",x),("y",y),("s_star",s),("kappa",kap),
                   ("chi",chi),("nu",nu),("T1",T1),("tau_trial",trial),("xi",xi),
                   ("Schur_margin",schur),("spin_minor",det)]:
        record(name,b.show(17))
        rows.append((name,*b.show(18)[1:-1].split(",")))
    record("The trial slope is an upper bound for the variational infimum.")

# Active basis with spin up first in each spatial pair. A spectator-minor
# computation implements the full spatial two-body tensor including spin selection.
STATES=list(combinations(range(8),3))
PAIRS=list(combinations(range(3),2))
KEYS=["core"]+["L"+str(i) for i in range(4)]
KEYS+=["J%d%d"%(i,j) for i in range(4) for j in range(i,4)]
KEYS+=["K%d%d"%(i,j) for i in range(4) for j in range(i+1,4)]
assert len(KEYS)==21
def jk(letter,i,j):
    return letter+str(min(i,j))+str(max(i,j))
def bare(a,b,c,d):
    if (a-b)%2 or (c-d)%2:
        return None
    a,b,c,d=(q//2 for q in (a,b,c,d))
    if a==b and c==d:
        return jk("J",a,c)
    if (a==c and b==d) or (a==d and b==c):
        return jk("K",a,b)
    return None
def assemble():
    basis={key:{} for key in KEYS}
    def add(key,r,c,v):
        if key is not None:
            basis[key][r,c]=basis[key].get((r,c),0)+v
    for r in STATES:
        add("core",r,r,1)
        for i in r:
            add("L"+str(i//2),r,r,1)
        for col in STATES:
            for (i,k),(j,l) in product(PAIRS,repeat=2):
                if r[3-i-k]!=col[3-j-l]:
                    continue
                sign=(-1)**(i+j+k+l)
                add(bare(r[i],col[j],r[k],col[l]),r,col,sign)
                add(bare(r[i],col[l],r[k],col[j]),r,col,-sign)
    for key in basis:
        mat=basis[key]
        assert all(val==mat.get((col,r),0) for (r,col),val in mat.items())
        basis[key]={k:v for k,v in mat.items() if v}
    return basis
MAT=assemble()
def radial(key):
    if key=="core":
        return Q(5,8)
    if key=="L0":
        return 2*Q(17,81)-Q(16,729)
    if key[0]=="L":
        return 2*Q(59,243)-Q(112,6561)
    if key=="J00":
        return Q(77,512)
    if key[1]=="0":
        return Q(83 if key[0]=="J" else 15,512)
    if key[0]=="J":
        return Q(501 if key[1]==key[2] else 447,2560)
    return Q(27,2560)
def ref_matrix():
    m={}
    for name,mat in MAT.items():
        for k,val in mat.items():
            m[k]=m.get(k,Q(0))+radial(name)*val
    return m
C0=ref_matrix()
H={k:I(t) for k,t in C0.items()}
for j in STATES:
    H[j,j]=H[j,j]-a-s*(2-sum(t<2 for t in j))+mu

# Complex amplitudes consist of an ordered pair of real intervals.
zero=I(0)
one=I(1)
zz=zero,zero
def prod(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1])
def add(a,b):
    return (a[0]+b[0],a[1]+b[1])
def scale(a,k):
    return (a[0]*k,a[1]*k)
def mode(j):
    return {j:(one,zero)}
def combine(l,r,a,b):
    assert not (l.keys() & r.keys())
    return {**{k:scale(z,a) for k,z in l.items()},**{k:scale(z,b) for k,z in r.items()}}
def wedge(columns):
    result={}
    for seq in product(*[list(k) for k in columns]):
        if len(set(seq))!=3:
            continue
        sg=(-1)**sum(seq[i]>seq[k] for i,k in PAIRS)
        amp=prod(prod(columns[0][seq[0]],columns[1][seq[1]]),columns[2][seq[2]])
        ix=tuple(sorted(seq))
        result[ix]=add(result.get(ix,zz),scale(amp,sg))
    return result
def entry(l,m,r):
    val=zz
    for (i,j),v in m.items():
        if i in l and j in r:
            a,b=l[i]
            val=add(val,scale(prod((a,-b),r[j]),v))
    return val
def real(l,m,r):
    re,im=entry(l,m,r)
    close(im,0,"imaginary")
    return re
def direction(v):
    L=sqrt(sum(x*x for x in v))
    return [I(t)/L for t in v]
def cross(a,b):
    return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def frame(axis):
    k=next(k for k in range(3) if axis[(k+1)%3] or axis[(k+2)%3])
    a=cross(axis,[int(i==k) for i in range(3)])
    return direction(a),direction(cross(axis,a)),direction(axis)
def block(axis):
    u,v,e=frame(axis)
    def circ(spin,sg):
        return {2*j+2+spin:(u[j]/sqrt(2),sg*v[j]/sqrt(2)) for j in range(3)}
    def line(spin):
        return {2*j+2+spin:(e[j],zero) for j in range(3)}
    U=combine(mode(0),circ(1,-1),sqrt(1-x),sqrt(x))
    V=combine(mode(1),circ(0,1),sqrt(1-y),sqrt(y))
    Uh=combine(mode(0),circ(1,-1),-sqrt(x),sqrt(1-x))
    Vh=combine(mode(1),circ(0,1),-sqrt(y),sqrt(1-y))
    return [U,V,line(0)],[(0,line(1)),(1,line(1)),(2,Uh),(2,Vh),(2,circ(0,-1)),(2,circ(1,1))]
def paired(i):
    result={}
    for m in range(4):
        if m==i:
            continue
        weight=sqrt(1-gamma) if m==0 else -sqrt(gamma/2)
        result[tuple(sorted((2*i,2*m,2*m+1)))]=(weight,zero)
    return result

def angular():
    axes=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),
          (1,1,1),(-1,1,1),(3,-2,4),(4,3,-2),(3,4,12),(2,3,6),
          (0,-3,4),(-5,0,-12),(-4,3,0),(1,-7,11)]
    D=[wedge(block(axis)[0]) for axis in axes]
    f=[paired(i) for i in (1,2,3)]
    for state in D:
        close(real(state,MAT["core"],state),1,"Slater norm")
        close(real(state,H,state),0,"reference support contact")
    for state in f:
        close(real(state,C0,state),ec,"correlated reference energy")
    tests=0
    for name,mat in MAT.items():
        def J(i,j):
            return I(int(name==jk("J",i,j)))
        def K(i,j):
            return I(int(name==jk("K",i,j)))
        F=[real(state,mat,state) for state in D]
        for i,j,k in [(1,2,3),(2,1,3),(3,1,2)]:
            Bi=(p-gamma)*(J(0,0)-J(0,j)-J(0,k))
            Bi+=(sqrt(2*gamma*(1-gamma))-A*B-(gamma-p))*(K(0,j)+K(0,k))
            Bi+=(p/4-gamma/2)*(J(j,j)+J(k,k))+p/2*J(j,k)-gamma*K(j,k)
            Bi+=(x-gamma)*(K(0,i)+(K(i,j)+K(i,k))/2)
            close(F[i-1]-real(f[i-1],mat,f[i-1]),Bi,"B "+name)
        for axis,expected in zip(axes,F):
            a=direction(axis)
            sq=[t*t for t in a]
            estimate=sum(F[i]*sq[i] for i in range(3))
            for i,j in combinations(range(1,4),2):
                delta=J(i,i)+J(j,j)-2*J(i,j)-4*K(i,j)
                estimate+=chi*delta*sq[i-1]*sq[j-1]
            close(estimate,expected,"angular "+name)
            tests+=1
    record("21 independent real reflection-invariant coefficient directions.")
    record(tests,"angular contacts and",3*len(KEYS),"paired-versus-determinant differences passed.")

def hessian():
    cols,odd=block((0,0,1))
    def replace(*idx):
        x=list(cols)
        seen=set()
        for i in idx:
            slot,vec=odd[i]
            if slot in seen:
                return {}
            seen.add(slot)
            x[slot]=vec
        return wedge(x)
    D0=replace()
    vec=[replace(i) for i in range(6)]
    diag=[T1+y*D1,A1,B1,aux(x),v*x]
    for i,b in enumerate(diag):
        close(real(vec[i],H,vec[i]),b,"diagonal Hessian "+str(i))
    mixed={(1,2):(-u*B-v*A,-u*B),(0,3):(u*A+v*B,0),(0,4):(0,v*sqrt(x)),(3,4):(0,0)}
    tests=0
    for i,j in combinations(range(6),2):
        if (i,j) not in mixed and ((i in (0,3,4))==(j in (0,3,4))):
            continue
        a,b=mixed.get((i,j),(0,0))
        close(real(vec[i],H,vec[j]),a,"conjugated "+str((i,j)))
        close(real(D0,H,replace(i,j)),b,"ordinary "+str((i,j)))
        tests+=2
    record("Hessian checked from normalized graph numerators: 5 diagonal and",tests,"mixed coefficients.")
    record("All complex comparisons enclose zero residual with width below 10^-19.")

if __name__=="__main__":
    bounds()
    angular()
    hessian()
    with (ROOT/"response.csv").open("w",encoding="utf-8",newline="") as f:
        stream=csv.writer(f,lineterminator="\n")
        stream.writerow(("quantity","lower","upper"))
        stream.writerows(rows)
    record("PASS. Finite tests do not prove the continuum statements or the external spectral inputs.")
    report="\n".join(log)+"\n"
    (ROOT/"response.log").write_text(report,encoding="utf-8",newline="\n")
    print(report,end="")
