"""Rational certificate for the neutral Thomas-Fermi integrals.

All polynomial coefficients and scalar approximations are integers on a
common fixed-point grid. Bounds are checked after the construction, so the
rounded recurrence is just a way to find candidate polynomials.
"""
from fractions import Fraction as Q
from math import isqrt

B = 10**80
N = 640
EPS = B//10**46


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def scale(a, k):
    return [k*x for x in a]


def total(*arrays):
    v = [0]*max(map(len, arrays))
    for a in arrays:
        for j, x in enumerate(a):
            v[j] += x
    return v


def conv(a, b):
    # Exact convolution, no rescaling.
    v = [0]*(len(a)+len(b)-1)
    for j, x in enumerate(a):
        if x:
            for k, y in enumerate(b):
                v[j+k] += x*y
    return v


def product(a, b):
    return [x//B for x in conv(a, b)]


def deriv(a):
    return [j*x for j, x in enumerate(a)][1:]


def norm(a):
    return sum(map(abs, a))


def xt(a):
    return total(a, [0]+scale(a, -1))


def dot(a, b, n):
    return sum(a[i]*b[n-i] for i in range(max(0,n+1-len(b)), min(len(a),n+1)))


def majorana():
    # D = 1-t^2 u = y E, t=1-y, and D u_y = 8(1-t u^2).
    u = [B, 9*B-isqrt(73*B*B)]
    D = [0, 2*B-u[1]]
    for n in range(2, N+1):
        cost = sum(D[j]*(n+1-j)*u[n+1-j] for j in range(2,n))
        cost += (2*u[-1]-u[-2])*u[1] + 8*(dot(u,u,n)-dot(u,u,n-1))
        u.append(-cost//(n*D[1]-u[1]+16*B))
        D.append(-u[n]+2*u[n-1]-u[n-2])
    D = total([B], scale(xt(xt(u)), -1))
    E = D[1:]
    residual = total(conv(D,deriv(u)), scale(xt(conv(u,u)),8), [-8*B*B])
    check(u[0]==B and u[1]*10>4*B and min(u)>=0 and sum(u)<3*B, "profile")
    check(D[0]==0 and E[0]-norm(E[1:])>=9*B//10 and norm(E)<3*B, "denominator")
    check(residual[0]==0 and norm(residual)<EPS*B, "Abel residual")
    inv = [B*B//E[0]]
    for n in range(1,N+1):
        inv.append(-dot(E,inv,n)//E[0])
    ires = total(conv(E,inv),[-B*B])
    f = product(xt(u),inv)[:N+1]
    fres = total(conv(E,f),scale(xt(u),-B))
    beta = f[0]
    H = [0]+[x//j for j,x in enumerate(f[1:],1)]
    H[0] = -sum(H)
    check(norm(inv)<2*B and norm(ires)<EPS*B, "inverse residual")
    check(norm(f)<2*B and norm(fres)<EPS*B, "quotient residual")
    check(6*B<beta*10<7*B and sum(H)==0, "singular exponent")
    check(norm(H)<B and norm(deriv(H))<B, "log profile")
    check(norm(total([0]+deriv(H),scale(f,-1),[beta]))<EPS, "log residual")
    return u,E,inv,f,H


def exppoly(H,k):
    # First solve for all coefficients with constant term 1, then use
    # the endpoint value at y=1 to fix the normalization.
    dh = scale(deriv(H),k)
    a=[B]
    for j in range(1,N+1):
        a.append(dot(dh,a,j-1)//(j*B))
    den=sum(a)
    P=[x*B//den for x in a]
    res=total(scale(deriv(P),B),scale(conv(dh,P),-1))
    check(norm(P)<5000*B and norm(res)<EPS*B and abs(sum(P)-B)<EPS, "power residual")
    return P



def root_bracket(u):
    # Enclose t^2 u(1-t) = 1/3 by rational sign tests.
    def evaluate(t):
        v = 0
        for a in reversed(u):
            v = a+(B-t)*v//B
        return 3*t*t*v//(B*B)-B

    lo,hi = B//4, 3*B//4
    for _ in range(116):
        v = (lo+hi)//2
        if evaluate(v) < 0:
            lo=v
        else:
            hi=v
    lo -= B//10**32
    hi += B//10**32
    check(evaluate(lo)<-B//10**36 and evaluate(hi)>B//10**36, "maximum signs")
    check(B//4 <= lo < hi <= 3*B//4 and (hi-lo)*10**31 < B, "maximum bracket")
    return lo,hi


def atan_inv(q):
    return sum((-1)**j*B//((2*j+1)*q**(2*j+1)) for j in range(100))


def log_small(a,b):
    # log(a/b), 1 <= a/b <= 2, using 2 atanh((a-b)/(a+b)).
    check(0 < b <= a <= 2*b, "log argument")
    v = B*(a-b)//(a+b)
    r = v*v//B
    out = 0
    for j in range(128):
        out += v//(2*j+1)
        v = v*r//B
    return 2*out


LOG2 = log_small(2,1)
LOG3 = log_small(3,2)+LOG2
PI = 16*atan_inv(5)-4*atan_inv(239)
LOGPI = log_small(PI,2*B)+LOG2
LOGAC = (4*LOG3+2*LOGPI)//3-LOG2


def log_grid(x):
    check(0<x and x<=256*B and x*256>=B, "log reduction")
    k=0
    while x<B:
        x*=2
        k-=1
    b=B
    while x>2*b:
        b*=2
        k+=1
    return k*LOG2 + log_small(x,b)


BERN = [Q(1,6), Q(-1,30), Q(1,42), Q(-1,30), Q(5,66), Q(-691,2730),
        Q(7,6), Q(-3617,510), Q(43867,798), Q(-174611,330),
        Q(854513,138), Q(-236364091,2730)]


def em(x):
    """1/(2x) plus Euler-Maclaurin corrections at x, scaled by B."""
    check(x>=256*B, "Euler-Maclaurin range")
    t = B*B//(2*x)
    for j,c in enumerate(BERN,1):
        t += c.numerator*B**(2*j+1)//(c.denominator*2*j*x**(2*j))
    check(abs(BERN[-1]) * 10**54 < 24*256**24, "remainder")
    return t


GAMMA = sum(B//k for k in range(1,256))-8*LOG2+em(256*B)


def psi_plus_gamma(a):
    # G(a) = sum_{n>=1} (1/n-1/(n+a)).
    check(0<a<13*B, "shift range")
    return (sum(B//k-B*B//(k*B+a) for k in range(1,256))
            + log_small(256*B+a,256*B)+em(256*B)-em(256*B+a))


def integrate(p,a):
    # Integrals with y^(a-1), additionally with log y or log(1-y).
    check(norm(p)<200000*B and len(p)<2500 and a>=3*B, "function bounds")
    G = psi_plus_gamma(a)
    I=Y=T=0
    for j,c in enumerate(p):
        z = a+j*B
        if j:
            G += B*B//z
        I += c*B//z
        Y -= c*B*B//(z*z)
        T -= c*G//z
    return I,Y,T


def ev(poly,x):
    v=0
    for c in reversed(poly):
        v=c+x*v//B
    return v


def constants():
    u,E,inv,f,H = majorana()
    beta = f[0]
    P6,P18 = exppoly(H,6),exppoly(H,18)
    m = scale(xt(xt(product(inv,P6))),24)
    n = scale(product(f,P18),18)
    M,Y,T = integrate(m,6*beta)
    D,J,K = integrate(n,18*beta)
    M_H = integrate(product(m,H),6*beta)[0]
    D_H = integrate(product(n,H),18*beta)[0]
    check(abs(M-B)+abs(D-B)<B//10**40, "two unit masses")
    # Entropy and finite part. No hypothesis about the slope is used.
    entropy = 3*(LOG2-LOGAC)*M//(2*B)-3*T+12*(beta*Y//B + M_H)
    integral = LOGAC*D//B + 2*K-2*(beta*J//B+D_H)
    left,right = root_bracket(u)
    t = (left+right)//2
    y = B-t
    log_peak = LOG2+LOGAC+2*log_grid(t)+4*(beta*log_grid(y)//B+ev(H,y))
    B3 = (32*(GAMMA+3*B//4)+16*(B//3-LOG2+integral))*B//(3*PI)
    C_local = (3*B-GAMMA-LOG2-2*entropy//3)*B**2//(9*PI**2)
    U_term = log_peak*B**2//(12*PI**2)
    return dict(integral=integral,entropy=entropy,log_peak=log_peak,
                B3=B3,C_local=C_local,U_term=U_term)


def certify():
    # Lower endpoints in units of 10^-18. The total allowance from
    # the proof includes scalar rounding and the continuous errors.
    targets = dict(integral=-1922798845121582156,
                   entropy=-2112304419898218504,
                   log_peak=-149464546712071466,
                   B3=631218923569452282,
                   C_local=35325519236403062,
                   U_term=-1261993732119381)
    computed = constants()
    safety = B//10**22
    unit = B//10**18
    for key, value in computed.items():
        lo = targets[key]*unit
        check(lo < value-safety and value+safety < lo+unit, key+" interval")
    return targets


if __name__=='__main__':
    targets = certify()
    print("PASS Majorana residuals, endpoint signs and integral bounds")
    for name, lo in targets.items():
        print(name, "in", (lo,lo+1), "times 10^-18")
