"""Independent shell calculation for the spherical obstruction.

The filled angular trial is used only for this check. The proof handles every
kinetic minimum at the same shell density by a width-independent upper bound.
"""
from __future__ import annotations
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"

import argparse
import csv
from fractions import Fraction as Fr
from math import pi
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre
from numpy.polynomial.legendre import legvander

TABLE=Path(__file__).resolve().parent/"obstruction.csv"
CX=.75*(3/pi)**(1/3)
COUNTS=(2,4,8,16,32,64,128,256,512)


def algebra():
    n = Fr(2,3)
    thin, thick = Fr(4,9),Fr(1,3)
    assert n+2*thin==Fr(14,9)
    assert 2*n < Fr(14,9) < Fr(5,3)
    assert (4*n+thin)/3==Fr(28,27)>1
    assert (4*n+thick)/3==1==3*n/2
    assert 2*Fr(1,6)==Fr(1,3)
    assert Fr(1,3)-Fr(1,9)*Fr(5,2)>0
    print("Exact exponents: kinetic 14/9, thin LDA 28/27, thick LDA and cap 1.")


@lru_cache(None)
def angular(m,extra):
    # Sum S=sum_{ell<m} (2ell+1)P_ell, then integrate S^2 P_k / 2.
    # Degrees are at most 4m-4. Both quadrature rules integrate polynomials
    # of these degrees exactly in real arithmetic.
    mu,weight=roots_legendre(2*m+extra)
    p=legvander(mu,2*m-2)
    S=p[:,:m]@(2*np.arange(m)+1)
    coeff=.5*(weight*S*S)@p
    assert abs(coeff[0]-m*m)<1.e-6*m*m
    assert min(coeff)>-1.e-8*m*m
    return coeff


def bump(t):
    u=(t-.1)/.8
    assert np.all(u>0.) and np.all(u<1.)
    g=np.exp(-.25/(u*(1-u)))
    gp=g*(1-2*u)/(3.2*u**2*(1-u)**2)
    return g,gp


@lru_cache(None)
def grid(n):
    # The smooth normalized radial function is zero outside [0.1,0.9].
    x,p=roots_legendre(n)
    u=(x+1)/2
    t=.1+.8*u
    wt=.4*p
    f,df=bump(t)
    norm2=wt@(f*f)
    q=.1+(t[:,None]-.1)*u[None,:]
    wq=(t[:,None]-.1)*p[None,:]/2
    fq,_=bump(q)
    # Integrate the ordered radial triangle to avoid a cusp at t=q.
    base=2*((wt*f*f)[:,None])*(wq*fq*fq)/norm2**2
    assert abs(base.sum()-1)<1.e-7
    return t,q,wt,f/np.sqrt(norm2),wt@(df*df)/norm2,base


def shell(m,exponent,n,extra):
    Z=m**3
    count=2*m*m
    width=Z**(-exponent)
    t,q,wt,g,derivative,base=grid(n)
    H=1+width*t
    L=1+width*q
    radial=base/H[:,None]
    ratio=L/H[:,None]
    coeff=angular(m,extra)
    exchange=0.
    for c in coeff:
        exchange += c * radial.sum()
        radial *= ratio
    lda=CX*(4*pi)**(-1/3)*count**(4/3)*width**(-1/3)*(
        wt@(g**(8/3)*H**(-2/3)))
    # Angular kinetic sum = sum (2 ell+1)*ell*(ell+1) over occupied ell.
    ell=np.arange(m,dtype=float)
    angular_kin=np.sum((2*ell+1)*ell*(ell+1))
    kinetic=count*derivative/(2*width**2)+angular_kin*(wt@(g*g/H**2))
    assert 0<exchange<.75*count**1.5
    return np.array([exchange,lda,kinetic])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate obstruction.csv")
    args=parser.parse_args()
    algebra()
    # The two-spin filled s shell is a direct Coulomb average of its orbital.
    x,_,_=shell(1,4/9,128,0)
    t,q,_,_,_,base=grid(128)
    assert abs(x-np.sum(base/(1+t[:,None])))<1.e-12
    print("Angular trials with Z=m^3 and N=2m^2, shell only.")
    print("m    Xthin/Z      Lthin/Z     Xthick/Z     Lthick/Z    gap/Z^(28/27)   refine")
    rows=[]
    for m in COUNTS:
        coarse=np.stack([shell(m,g,84,0) for g in (4/9,1/3)])
        fine=np.stack([shell(m,g,128,17) for g in (4/9,1/3)])
        ref=np.max(abs(coarse/fine-1))
        assert ref<1.e-5
        Z=m**3
        n=2*m*m
        (x1,l1,t1),(x2,l2,t2)=fine
        gap=(x1-l1-x2+l2)/Z**(28/27)
        print(f"{m:<4d} {x1/Z:.8f}   {l1/Z:.8f}   {x2/Z:.8f}   {l2/Z:.8f}   "
              f"{gap: .8f}      {ref:.3e}")
        rows.append(dict(m=m,Z=Z,N=n,thin_X=x1,thin_LDA=l1,thin_kinetic=t1,
                         thick_X=x2,thick_LDA=l2,thick_kinetic=t2,cap=.75*n**1.5,
                         rescaled_gap=gap,relative_refinement=ref))
    if args.write:
        with TABLE.open("w",encoding="utf-8",newline="") as fp:
            writer=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k:(v if isinstance(v,int) else f"{v:.14e}")
                                 for k,v in row.items()})
        print(f"Wrote {len(rows)} rows.")
    else:
        with TABLE.open(encoding="utf-8",newline="") as fp:
            data=csv.DictReader(fp)
            assert data.fieldnames==list(rows[0])
            prev=list(data)
        assert len(prev)==len(rows)
        for a,b in zip(prev,rows):
            for k,v in b.items():
                atol=5.e-6 if k=="relative_refinement" else 5.e-9
                assert np.isclose(float(a[k]),v,rtol=1.e-5,atol=atol)
        print(f"Checked {len(rows)} rows of obstruction.csv.")
    print("PASS. Angular trials test the shell bounds, not kinetic minimality.")


if __name__=="__main__":
    main()
