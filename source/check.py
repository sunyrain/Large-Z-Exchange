"""Exact algebra checks only. No numerical fitting or semiclassical error bounds."""
from sympy import symbols, diff, factor, integrate, sqrt, simplify, sin, cos, Rational as Q
if not __debug__:
    raise RuntimeError('Run the checks with assertions enabled.')
def check(expr):
    assert simplify(expr) == 0, simplify(expr)
t,s,u,v,x,y,z,w = symbols('t s u v x y z w',positive=True)
# Kepler change of variables. Compute all Jacobian factors from trajectory.
m=u*(w*w-1)/4-1/u
dt=2*(1+2*m*u+u*u)
time=2*u*(1+m*u+u*u/3)
D=w*u*u
expr=factor(Q(1,2)*dt/(time**2*D)*diff(m,w)*w*u**3/4)
kernel=9*w*((1+w*w)**2-4*w*w*z*z)/(32*(1+3*w*w)**2)
check(expr.subs(u,2/sqrt(1+w*w+2*w*z))-kernel)
check(integrate(kernel,(z,-1,1))-w/16-w/(2*(1+3*w**2)**2))
check(integrate((4*z*z-2)/64,(z,-1,1))+Q(1,48))
check(Q(1,12)-Q(1,48)-Q(1,16))
check((Q(1,48)+Q(1,8))/2-Q(7,96))
check((Q(7,12)-Q(1,9))/3-Q(17,108))
check(Q(7,12)/3-Q(21,108))
check(Q(1,9)/3-Q(4,108))
check(Q(3,4)*Q(10,81)-Q(10,108))
check(Q(1,4)-Q(17,108)-Q(5,54))
print('Kepler Jacobian, finite part and screened sum passed')
# Short-time Hessian and gradient contributions
f=(sin(u)-u*cos(u))/u**3
check(u*(sin(u)**2+f*((u*u-1)*cos(u)-u*sin(u)))+u*cos(2*u)-sin(2*u)-diff(sin(2*u)/(2*u),u))
check(-2*(Q(1,36)-Q(1,24))-Q(1,36))
print('Short-time local integrands passed')
from sympy import Function, Matrix, eye, trace
d,r=symbols('d r', positive=True)
def lap(f):
    return diff(f,r,2)+2*diff(f,r)/r
check(-lap(lap(sqrt(d*d+r*r)))-15*d**4/(d*d+r*r)**Q(7,2))
print('W: 3D radial bi-Laplacian passed')
# Response, coercivity and outer cutoff
kap=Q(5,2)
check((5-kap)/3-Q(5,6))
check(Q(5,6)-Q(9,10)+Q(1,15))
check(Q(7,18)+Q(7,6)-Q(14,9))
check((Q(14,9)+Q(5,3))/2-Q(29,18))
check(Q(4,3)+Q(7,27)-Q(43,27))
print('E, O, Y: exponents, electrostatic and response margins passed')
# W and O: exact identities on a noncommuting finite model
C=Matrix([[Q(3,5),Q(1,5),0],[Q(1,5),Q(2,5),Q(1,5)],[0,Q(1,5),Q(1,2)]])
F=Matrix([[1,2,3],[2,4,5],[3,5,7]])
P=Matrix.diag(1,0,1)
I=eye(3)
S=(I-P)*F*C*F*(I-P)+P*F*(I-C)*F*P
assert (F*C-P*F)*(C*F-F*P)==S-F*C*(I-C)*F
H=Matrix.diag(-4,1,-2)
U=Matrix.diag(3,5,7) # negative control: fails commutation with the cutoff
nu=Q(3,2)
K=H-(nu-1)*U
J=I
D=lambda B,A,X:trace(B*F*X*F-B*A*F*F)
ims=lambda B:2*F*B*F-F**2*B-B*F**2
def residual(K,U):
    return D(H,P,J)+D(K,J,P)-trace(ims(H)*(J+P))/2-(nu-1)*trace(F**2*U*(J-P))
assert F*U!=U*F and residual(K,U)==21
# In the continuum both the potential U and F multiply pointwise. H and F need not commute.
U=F+20*I
K=H-(nu-1)*U
assert F*U==U*F and H*F!=F*H and (-K).is_positive_definite
check(residual(K,U))
print('O, W: local excess identities on finite test matrices passed')
# P, G: the normalized radial equation and angular exponents.
from sympy import symbols, Function, Rational, diff, cancel, sqrt

def check_force(expression):
    assert cancel(expression) == 0

r, h = symbols('r h', positive=True)
m, q, T, S, V, beta, p = [Function(i)(r) for i in ('m', 'q', 'T', 'S', 'V', 'beta', 'p')]
dr = lambda x: diff(x, r)
R = lambda x: dr(dr(x)/x)/2 + (dr(x)/x)**2/4
for a in (m, q):
    check_force(R(a)-dr(dr(sqrt(a)))/sqrt(a))
    check_force(a*dr(R(a))/2-dr(dr(dr(a)))/4+dr(dr(a)**2/(4*a)))
# p' - beta' = 2m' beta / m - 2s / (r m)
check_force((m*dr(-(p+beta)/2)+dr(m*beta)-S/r).subs(
    dr(p), dr(beta)+2*dr(m)*beta/m-2*S/(r*m)))
d = m-q
g = dr(m)/m-dr(q)/q
check_force(dr(d/m)-q*g/m)
A = h**2*g/4
B0prime = -T*dr(m)/m**2+(S/r-d*dr(V))/m-h**2*dr(d/m)*R(q)/2
B1 = -T/m+h**2*d*R(q)/(2*m)+h**2*dr(q)*g/(4*q)
B2 = h**2*g**2/8
Traw = T + h**2/4*(dr(m)**2/m-dr(q)**2/q)
check_force(m*(dr(dr(A)+B1+B2)+B0prime)-h**2*dr(dr(dr(d)))/4+dr(Traw)-S/r+d*dr(V))
print('P: normalized radial pressure and integrated potential passed')
rat = Rational
# Write L=Z^(1/3)/B. Use L*max(L,(L^3 B^(5/2))^(1/4))^3.
check_force((1+3*rat(3,4))/3-rat(13,12))
check_force(-(1+3*rat(3,4))+rat(5,2)*rat(3,4)+rat(11,8))
eta = rat(1,11)
assert 1-4*(rat(1,3)-eta)>0
assert rat(1,3)-rat(7,2)*eta>0
assert rat(13,12)-rat(11,8)*eta<1
print('G: coarse outer exponents and endpoint margins passed')

from sympy import Rational as Q, Matrix, eye, trace, simplify
from itertools import combinations

def check_outer_response():
    kap=Q(5,2)
    scalar=Q(5,27)
    drift=Q(1,12)
    assert 2+(1-kap**2)/4>0
    assert (kap*(kap+1)+Q(1,10))/Q(119,10) < Q(3,4)
    assert Q(1,4)**2>Q(3,8)**3
    assert Q(1,10)<Q(7,4) and 1+kap==2*Q(7,4)
    assert (Q(1,2)-Q(3,8))*Q(7,4)==Q(7,8)*Q(1,4)
    assert scalar*(7-kap)==(5-kap)/3==Q(5,6)
    assert scalar*(3-kap)-drift==Q(1,108)
    assert (3-kap)/3==2*drift and drift<2*scalar
    assert scalar < Q(1,5)
    print('O: radial and angular margins, noise and tail exponents passed')

def check_outer_schur():
    # Four input modes with two electrons, two mixed orbitals in copy two.
    A=Matrix.diag(Q(3,5),Q(5,13),Q(8,17),Q(7,25))
    C=Matrix.diag(Q(4,5),Q(12,13),Q(15,17),Q(24,25))
    J=Matrix([[1,1],[1,-1],[1,1],[1,-1]])/4
    assert A**2+C**2==eye(4) and J.T*J==eye(2)/4
    assert A*J*J.T!=J*J.T*A
    v=Q(1,7)
    F=eye(4)+v*C**2
    X=v*C*A*J
    D=eye(2)+v*J.T*A**2*J
    B=F.row_join(X).col_join(X.T.row_join(D))
    S=F-X*D.inv()*X.T
    pairs=list(combinations(range(4),2))
    def wedge(M,extra=()):
        return Matrix([[M.extract(i+extra,j+extra).det() for j in pairs] for i in pairs])
    actual=wedge(B,(4,5))
    assert actual==D.det()*wedge(S)
    assert S.is_positive_definite
    assert (D.det()*wedge(F)-actual).is_positive_semidefinite
    assert trace(D-eye(2))==v*trace(A**2*J*J.T)
    print('O: two-particle exterior powers, all Schur-complement matrix elements and order passed')

check_outer_response()
check_outer_schur()
# W and B2.  The virial identity, trajectory derivatives and the summation rate.
from sympy import Matrix as Vec
x = Vec(symbols('X:3',real=True))
xi = Vec(symbols('p:3',real=True))
z0 = Vec(symbols('q:3',real=True))
r2=x.dot(x)
ell = x.cross(xi)
l2 = ell.dot(ell)
er = x/sqrt(r2)
a = xi - ell.cross(er)/l2
vp=symbols('vp',real=True)
def flow(f):
    return sum(diff(f,xx)*pp-diff(f,pp)*vp*xx/sqrt(r2) for xx,pp in zip(x,xi))
for i in range(3):
    check(factor(flow(ell[i])))
    check(factor(flow(a[i])-(1/r2-vp)*er[i]))
check(factor(flow((x-z0).dot(a))-(xi.dot(xi)-sqrt(r2)*vp-(1/r2-vp)*z0.dot(er))))
check(Q(1,4)*Q(1,4)-Q(1,16))
check(Q(1,4)*Q(1,3)-Q(1,12))
check(Q(7,12)/3-Q(21,108))
check(Q(1,9)/3-Q(4,108))
check(Q(3,4)*Q(10,81)-Q(10,108))
check(Q(1,4)-Q(17,108)-Q(5,54))
print('Escape function, narrow windows and unit conversion passed')

# S3. Enumerate every outcome of the two-coordinate rounding on a finite example.
def round_pairs(probability,occupations):
    fractional = [i for i,p in enumerate(occupations) if 0<p<1]
    if not fractional:
        yield probability, occupations
        return
    i,j = fractional[:2]
    x,y = occupations[i], occupations[j]
    up,down = min(1-x,y),min(x,1-y)
    for delta,weight in [(up,down/(up+down)),(-down,up/(up+down))]:
        new=list(occupations)
        new[i],new[j]=x+delta,y-delta
        yield from round_pairs(probability*weight,new)
occ = list(map(lambda a:Q(a,10), [2,4,1,5,8,10]))
events = list(round_pairs(Q(1),occ))
assert sum(p for p,_ in events)==1 and all(sum(y)==sum(occ) for _,y in events)
for i,x in enumerate(occ):
    assert sum(p*y[i] for p,y in events)==x
    for j in range(i):
        assert sum(p*y[i]*y[j] for p,y in events)<=x*occ[j]
print('S3: all branches of six-orbital fixed-number rounding passed')

# J3. Check finite Legendre product positivity and multiplicity normalization.
from sympy import legendre as leg
u = symbols('u', real=True)
for j in range(5):
    for l in range(j+1):
        pol = leg(j,u)*leg(l,u)
        coeff=[Q(2*p+1,2)*integrate((pol*leg(p,u)).expand(),(u,-1,1)) for p in range(j+l+1)]
        assert min(coeff)>=0 and sum(coeff)==1
        assert all(x==0 for x in coeff[:j-l])
        check(sum(c*leg(i,u) for i,c in enumerate(coeff))-pol)
print('J: Legendre products, positivity and normalization for all degrees 0 through 4 passed')

from sympy import Function, Rational, diff, simplify, sympify, symbols
r,h=symbols('r h',positive=True)
omega,v,V,B=[Function(i)(r) for i in ('omega','v','V','B')]
g=2*diff(omega,r)/omega
A=h*h*g/4
B2=h*h*g*g/8
H=lambda u:-h*h*diff(u,r,2)/2+V*u
assert simplify(diff(A,r)+B2-h*h*diff(omega,r,2)/(2*omega))==0
assert simplify(H(omega*v)+(diff(A,r)+B2+B)*omega*v
                -omega*(H(v)-h*h*g*diff(v,r)/2+B*v))==0
print('M: exact density-ratio conjugation and scalar remainder passed')

# B1: zero-energy angular sweep and TF identities.
p,v,y,d=symbols('p v y d', positive=True)
def tf(expr):
    return diff(expr,p)*(p+p*p-v)+diff(expr,v)*(3-p)*v/2
q=(12-v)/(3-p)
check(tf(q)-q*q+7*q+6-Q(3,2)*(3-p)*q)
check(tf(p)/(3-p)-q+7-(3-p))
assert 0 < (sqrt(73)-7)/2 < 1
print('B1: two differential identities and exponent for the TF profile passed')
# E: the commutator and pair deficit for a high-low pair.
gi,gj=symbols('gi gj')
check(gi*(1-gj)+gj*(1-gi)-(gi-gj)-2*gj*(1-gi))
print('E: high-low pair coefficient in the variance bound passed')
