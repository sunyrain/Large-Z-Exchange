"""Rational certificate for Occupied orbitals and the correlation constant.
Python 3.10+, standard library only. Recreates coefficients.csv and coefficients.log.
"""
import csv
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
root=Path(__file__).resolve().parent
report=[]
def record(*items):
    report.append(" ".join(map(str,items)))

from fractions import Fraction as F
from math import factorial
from functools import lru_cache

@lru_cache(None)
def M(k,p):
    return F(factorial(k),p**(k+1))
@lru_cache(None)
def kernel(i,j,l,a):
    q=a+1
    def H(i,j):
        # r>s. r^(i+1-l) s^(j+2+l)
        m=i+1-l
        n=j+2+l
        outer=sum(M(m,q)*q**k/F(factorial(k))*M(n+k,2*q) for k in range(m+1))
        inner=M(n,q)*(M(m,q)-sum(q**t*M(m+t,2*q)/factorial(t) for t in range(n+1)))
        assert outer==inner
        return outer
    return 4*(H(i,j)+H(j,i))/(2*l+1)

def inverse_solve(A,b):
    n=len(A)
    assert all(A[i][j]==A[j][i] for i in range(n) for j in range(n))
    m=[list(A[i])+[b[i]] for i in range(n)]
    for col in range(n):
        assert m[col][col]>0
        piv=m[col][col]
        for j in range(col+1,n+1):
            m[col][j]/=piv
        for i in range(n):
            if i==col:continue
            x=m[i][col]
            for j in range(col+1,n+1):
                m[i][j]-=x*m[col][j]
    x=[r[-1] for r in m]
    assert all(sum(t*z for t,z in zip(row,x))==v for row,v in zip(A,b))
    return x

def channel(l,a,n):
    # R_i=r^i exp(-a r), i>=l, orth constraints
    a=F(a)
    def mom(i):
        return [M(i+2,a+1),2*M(i+2,a+F(1,2))-M(i+3,a+F(1,2))] if l==0 else [M(i+3,a+F(1,2))] if l==1 else []
    basis=[]
    count=len(mom(l))
    for i in range(l+count,l+count+n):
        P={i:F(1)}
        if l==0:
            A,B=mom(0)
            C,D=mom(1)
            assert A*D!=B*C
            U,V=mom(i)
            P[0]=(C*V-D*U)/(A*D-B*C)
            P[1]=(B*U-A*V)/(A*D-B*C)
        if l==1:
            assert mom(1)[0]!=0
            P[1]=-mom(i)[0]/mom(1)[0]
        assert all(sum(P[j]*mom(j)[h] for j in P)==0 for h in range(count))
        basis.append(P)
    def bilinear(P,Q,func):
        return sum(b*c*func(i,j) for i,b in P.items() for j,c in Q.items())
    def matrix(func): return [[bilinear(P,Q,func) for Q in basis] for P in basis]
    S=matrix(lambda i,j:M(i+j+2,2*a))
    T=matrix(lambda i,j:((i*j+l*(l+1))*M(i+j,2*a)-(a*(i+j)+2)*M(i+j+1,2*a)+(a*a+1)*M(i+j+2,2*a))/2)
    K=matrix(lambda i,j:kernel(i,j,l,a))
    pairs=[(i,j) for i in range(n) for j in range(i,n)]
    def terms(i,j):
        return [(i,j)] if i==j else [(i,j),(j,i)]
    H=[[sum(T[i][k]*S[j][h]+S[i][k]*T[j][h] for (i,j) in terms(*row) for (k,h) in terms(*col)) for col in pairs] for row in pairs]
    v=[sum(K[i][j] for i,j in terms(*q)) for q in pairs]
    sol=inverse_solve(H,v)
    return (2*l+1)*sum(x*y for x,y in zip(v,sol))

def bounds(x,digits=17):
    m=10**digits
    def fixed(n):
        return str(n//m)+"."+str(n%m).zfill(digits)
    assert x>=0
    return fixed((x*m)//1),fixed(-((-x*m)//1))

def channels():
    total=F(0)
    pivots=0
    rows=[]
    for l in range(14):
        a,n=(F(3,2),10) if l<2 else (F(2+l//2),7)
        value=channel(l,a,n)
        assert value>0 and type(value)==F
        total+=value
        pivots+=n*(n+1)//2
        rows.append((l,2*l+1,str(a),n,n*(n+1)//2,*bounds(value),*bounds(total)))
    assert F(".03501377540406")<total<F(".03501377540407")
    assert total>F(".035")
    record("Fourteen angular momenta, both radial integration orders identical.")
    record("All lower-shell moment exclusions exact. Positive elimination pivots:",pivots)
    record("All symmetric product systems checked by exact substitution.")
    record("Core-pair lower bound, enclosing endpoints in hartree:",*bounds(total))
    with (root/"coefficients.csv").open("w",encoding="utf-8",newline="") as f:
        write=csv.writer(f,lineterminator="\n")
        write.writerow(("l","harmonics","radial_exponent","radial_dimension","symmetric_dimension",
                        "channel_lower","channel_upper","cumulative_lower","cumulative_upper"))
        write.writerows(rows)

def harmonics():
    # Real harmonic polynomials in two Cartesian directions, independent of the third.
    p={(3,0):1,(1,2):-3}
    q={(0,3):1,(2,1):-3}
    r={(4,0):1,(2,2):-6,(0,4):1}
    def add(result,key,x):
        result[key]=result.get(key,0)+x
    def laplace(poly):
        terms={}
        for (i,j),a in poly.items():
            if i>=2: add(terms,(i-2,j),i*(i-1)*a)
            if j>=2: add(terms,(i,j-2),j*(j-1)*a)
        return {t:c for t,c in terms.items() if c}
    result={}
    for (i,j),a in p.items():
        add(result,(i+1,j),a)
    for (i,j),a in q.items():
        add(result,(i,j+1),a)
    assert result==r
    assert all(laplace(poly)=={} for poly in (p,q,r))
    record("Both cubic tests and the resulting quartic have zero Laplacian.")

def forms():
    # Explicit radial checks of the positive core--s cost and derivative of a dilation.
    E0=-F(11,8)
    assert F(-5,4)-E0==F(1,8)
    assert F(-1,18)+F(1,8)>0
    def radial(poly,a):
        return sum(c*M(k,a) for k,c in poly.items())
    # At principal quantum number 1,2 these are r^2 times the squared radial functions.
    ref=[({2:F(4)},2,F(1)),({2:F(1,2),3:-F(1,2),4:F(1,8)},1,F(1,4)),
         ({4:F(1,24)},1,F(1,4))]
    for P,a,rinv in ref:
        assert radial(P,a)==1
        assert radial({k-1:c for k,c in P.items()},a)==rinv
    for g in (F(1,100),F(".0271583383187"),F(1,3)):
        ms=2-2*g
        assert F(3,8)*(1-ms/2)==F(3,8)*g>0
        n=2+ms+3*g+(1-g)
        assert n==5
        assert 2+(n-2)*F(1,4)==-2*E0
        for t in (F(1,3),F(1),F(5,2)):
            # Separate test on a scaled one-body charge 1-t*lambda.
            e1=-2*E0*t
            e2=E0*t*t
            Q=-t*t*E0
            assert Q==2*e1*e1/11 and Q+e2==0
            assert -2*Q==-t*e1
    for order in range(1,101):
        R=8*(order+1)
        omega=F(1,4*R)
        assert R*omega<F(1,2)
        assert F(R,4)>=order+1
        assert 1+R*(F(3,8)-omega)>=order+1
        assert F(1,8)+1-F(7,8)<F(3,8)
    record("Hydrogenic moments, core--s rotations, dilation signs and 100 cutoff exponents passed.")

if __name__=="__main__":
    channels()
    harmonics()
    forms()
    record("PASS. The projected lower bound is not a numerical evaluation of full correlation.")
    record("No test here proves a continuum expansion or the supporting spectral results.")
    text="\n".join(report)+"\n"
    (root/"coefficients.log").write_text(text,encoding="utf-8",newline="\n")
    print(text,end="")
