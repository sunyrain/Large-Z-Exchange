#!/usr/bin/env python3
"""Check the first variation and a constant shift of the Coulomb threshold.

Run after placing check_quantum.py in the same directory. No fitted parameters.
The numerical integrations are diagnostics, not certified error enclosures.
"""
import argparse
import math
import sys

import check_quantum as cq
import sympy as sp

np, PI = cq.np, cq.PI


def symbolic():
    def zero(expr, label):
        if sp.simplify(expr) != 0:
            raise ArithmeticError(label)
        print("PASS", label)
    r,s,t,z,k,h = sp.symbols("r s t z k h",positive=True)
    c=(s*s+t*t-r*r)/(2*s*t)
    eik=2*(1+c)/(s+r+t)+2*(1-c)/(s+r-t)
    zero(eik-2/s, "direct eikonal at the second endpoint")
    a=sp.sin(k*z)/z**2
    zero((sp.diff(a,z,2)+2*sp.diff(a,z)/z+k*k*a)/2-
         (sp.sin(k*z)-k*z*sp.cos(k*z))/z**4, "free factor away from the pole")
    pole=sp.limit(t*h**-3*sp.sin(k*t/h)/(2*sp.pi**2*(t/h)**2),t,0)
    zero(-4*sp.pi*h*h*pole/2+k/sp.pi,"Coulomb delta coefficient")
    n=sp.symbols("n",positive=True)
    d=sp.Rational(3,4)*(3/sp.pi)**sp.Rational(1,3)*n**sp.Rational(4,3)
    zero(sp.diff(d,n).subs(n,k**3/(3*sp.pi**2*h**3))-k/(sp.pi*h),
         "unpolarized density derivative")
    for p, power, cost, label in (
        (sp.Rational(4,9),sp.Rational(3,2),sp.Rational(2,3),"screened radius"),
        (sp.Rational(5,12),sp.Rational(2),sp.Rational(5,6),"atomic radius"),
        (sp.Rational(1,3),sp.Rational(2),sp.Rational(2,3),"screened oscillatory shell"),
        (sp.Rational(1,3),sp.Rational(5,2),sp.Rational(5,6),"atomic oscillatory shell")):
        zero(p*power-cost, label)
    zero(sp.Rational(7,24)*sp.Rational(5,12)-sp.Rational(35,288),
         "atomic inner logarithm")
    zero(sp.Rational(7,24)*sp.Rational(4,9)-sp.Rational(7,54),
         "screened inner logarithm")
    zero(3*sp.Rational(7,24)-sp.Rational(7,8),"log log coefficient at the common endpoint")
    # Monotone powers R=Z**p with 1/3<=p<=4/9. Check both endpoints.
    for p in (sp.Rational(1,3),sp.Rational(4,9)):
        rhs=sp.Rational(1,3)-p/2
        for c in (0,sp.Rational(2,3)-3*p/2,
                  sp.Rational(1,6)-p/2,
                  -sp.Rational(1,6)+p/2):
            if c>rhs:
                raise ArithmeticError("localized commutator cost")
    print("PASS localized commutator exponents for both endpoints")
    # For b in [0,1], a lowers a local count n by b.
    u,v,w=sp.symbols("u v w",real=True)
    count=lambda x,y:(x*x-y)/2
    zero(count(u,v)-count(u-w,v-w*w)-w*(u-w),
         "smooth pair-count commutator on an occupation vector")


def evaluate(M, order, degree, base):
    """Nuclear focal distances, pure P and Q equal to removed full shells."""
    targets = [(a, math.ceil(M**(1+a/2)/math.sqrt(2)-0.5)) for a in (1.0,1.5)]
    N=max(base,max(n for a,n in targets)+10)
    ns,w=cq.nodes(N,degree)
    Qmax=5.
    p,wp=cq.panel_rule(0.,1.,M,order)
    q,wq=cq.panel_rule(1.,Qmax,M,order)
    U,V=2*M*M*p*p, 2*M*M*q*q
    A,B=cq.radial(U,ns)
    C,D=cq.radial(V,ns)
    P,Q=p[:,None],q[None,:]
    weight = 16*M**10/PI*(P*P+Q*Q-1)*(P*wp[:,None])*(Q*wq[None,:])
    dist=Q**2-P**2
    def ker(i):
        return ((B[:,i]*w[i])@C[:,i].T-(A[:,i]*w[i])@D[:,i].T)/(V[None,:]-U[:,None])
    def xa(K):
        return float(np.sum(weight*K*K))
    def mass(K,q0):
        out=M*q0-float(np.sum(dist*weight*K*K))
        cq.require(out>=-2.e-9,"row mass larger than projection identity")
        return max(0.,out)
    def lda(q0):
        return 0.75*(3/PI)**(1/3)*(2*q0)**(4/3)*M*M

    full=ker(slice(None))
    den=cq.density(M,ns,w)
    xP=xa(full)
    mP=mass(full,den)
    rows=[]
    for power,n in targets:
        keep=slice(0,n)
        remove=slice(n,None)
        cq.require(ns[n-1]==n and ns[n]==n+1, "deterministic threshold")
        densq=cq.density(M,ns[remove],w[remove])
        G=ker(keep)
        removed=full-G
        dX=xa(G)-xP
        L0=lda(den)
        dL=lda(den-densq)-L0
        linearX=-2*float(np.sum(weight*full*removed))
        linearL=-2*M**2*(6*den/PI)**(1/3)*densq
        quad=xa(removed)
        cq.require(abs(dX-linearX-quad)<2.e-10,"polarization identity")
        mQ=mass(removed,densq)
        mG=mass(G,den-densq)
        pair_tail=2*math.sqrt(mP*mQ)/(Qmax**2-1)
        full_tail=max(mP,mG)/(Qmax**2-1)
        eps=M*M/(2*(n+0.5)**2)
        cq.require(eps*M**power<=1.0+1.e-12, "unexpected shift")
        cq.require(linearL < 0 and linearX < 0, "first variation sign")
        rows.append(dict(inv_h=M,trial_power=power,last_occupied=n,epsilon=eps,
                     linear_x_cut=linearX,linear_lda=linearL,
                     linear_residual_cut=linearX-linearL,linear_tail_estimate=pair_tail,
                     linear_relative_upper=(abs(linearX-linearL)+pair_tail)/abs(linearL),
                     exchange_delta_cut=dX,lda_delta=dL,defect_delta_cut=dX-dL,
                     defect_tail_estimate=full_tail,exchange_quadratic_cut=quad))
    return rows


def compare():
    out=[]
    for j in (24,48,72,96,120):
        M=j*PI/(4*math.sqrt(2))
        a=evaluate(M,10,24,128+math.ceil(7*M))
        b=evaluate(M,14,32,130+math.ceil(9*M))
        for lo,hi in zip(a,b):
            gap=max(abs(lo[k]-hi[k]) for k in ("linear_residual_cut","defect_delta_cut"))
            hi["refinement_gap"]=gap
            cq.require(gap<1.e-6,"panel refinement")
            cq.require(hi["linear_relative_upper"]<0.3,"weak cancellation")
            print(f"  M={M:8.4f}  alpha={hi['trial_power']:.1f}  n={hi['last_occupied']:4d}  "
                  f"dXlin={hi['linear_x_cut']:+.8f}  dLlin={hi['linear_lda']:+.8f}  "
                  f"relative<={hi['linear_relative_upper']:.6f}*  "
                  f"defect={hi['defect_delta_cut']:+.8f}  "
                  f"tail<={hi['defect_tail_estimate']:.3g}*  refinement={gap:.3g}",flush=True)
            out.append(hi)
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true",help="regenerate transfer.csv")
    p.add_argument("--algebra-only",action="store_true",help="skip numerical integrations")
    args=p.parse_args()
    print(f"Python {sys.version.split()[0]} SymPy {sp.__version__} NumPy {np.__version__} "
          f"SciPy {cq.scipy.__version__} mpmath {cq.mp.__version__}")
    symbolic()
    if not args.algebra_only:
        cq.save_or_compare("transfer.csv",compare(),args.write)
        print("* The outer bounds use numerical row masses. Integration is not interval certified.")
        print("A constant scalar shift tests cancellation; this is not a many-body simulation.")
