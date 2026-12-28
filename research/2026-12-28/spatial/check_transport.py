"""Offline checks of signed localization and the radial change of variables.

The radial tests use an exact filled Coulomb 1s level for product rules
and a separate r^(-4) field for the Thomas-Fermi cancellation. No numerical
assumption on a physical many-electron density is made.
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
import numpy as np
from scipy.special import roots_legendre

TABLE=Path(__file__).resolve().parent/"transport.csv"


def signed_energy():
    # Dirichlet basis for -d^2/2 - 112 in (0,1). G need not commute with H.
    x,w=roots_legendre(200)
    x,w=(1+x)/2,w/2
    wave=np.arange(1,14)*pi
    energies=.5*wave**2-112.
    u=np.sqrt(2)*np.sin(np.outer(x,wave))
    du=np.sqrt(2)*np.cos(np.outer(x,wave))*wave[None,:]
    rng=np.random.default_rng(714729)
    v=np.linalg.qr(rng.normal(size=(len(wave),len(wave))))[0]
    occ=rng.random(len(wave))
    f,df=u@v,du@v
    ef=(u*energies)@v
    hq=(u**2)@np.minimum(energies,0)
    density=(f**2)@occ
    excess_row=(ef*f)@occ-hq

    def excess(m,dm):
        kinetic=.5*((m[:,None]*df+dm[:,None]*f)**2)@occ
        return w@(kinetic-m*m*(112*density+hq))

    one=w@excess_row
    err=abs(one-excess(np.ones_like(x),np.zeros_like(x)))
    for j in range(1,10):
        m=1+.5*np.sin((j+.25)*pi*x)
        dm=.5*(j+.25)*pi*np.cos((j+.25)*pi*x)
        signed=w@(m*m*excess_row)
        err=max(err,abs(signed+.5*(w@(density*dm**2))-excess(m,dm)))
        for t in (-.2,-.07,.07,.2):
            v=np.sqrt(1+t*m*m)
            dv=t*m*dm/v
            d=excess(v,dv)
            expected=one+t*signed+.5*t*t*(w@(density*m*m*dm*dm/(v*v)))
            assert d>0
            err=max(err,abs(d-expected))
    assert err<2.e-9
    print(f"Dirichlet product rule and signed localization, max error = {err:.3e}")


def paired_balls():
    full=.5*np.kron(np.ones((2,2)),np.eye(2))
    mixed=.5*np.eye(4)
    assert np.allclose(full@full,full)
    assert np.allclose(np.diag(full),np.diag(mixed))
    assert np.allclose(full[:2,:2],mixed[:2,:2])
    delta=full-mixed
    # At unit orbital radius the Coulomb integral of opposite balls
    # centered four units apart equals 1/4 by the radial Newton formula.
    assert np.sum(delta**2)/8==.125
    assert Fr(4,21)*7==Fr(4,3)
    assert Fr(2,3)+2*Fr(1,3)==Fr(4,3)
    assert Fr(4,3)-2*Fr(1,6)==1
    # Powers with h=Z^(-1/3), ignoring the explicit L and L^2 factors.
    for beta in (Fr(1,4),Fr(1,2),Fr(5,6),Fr(11,12)):
        move=2-beta
        physical_energy_h=-4-1+2*move-2
        assert -physical_energy_h/3==1+2*beta/3
        assert move+beta-2==0
    assert 1+2*Fr(1,2)/3==Fr(4,3)
    assert 1+2*Fr(5,6)/3==Fr(14,9)
    print("Paired two-spin matrices and critical power exponents passed.")


def inward_layer():
    # Exact angular reduction of the exchange increment of a filled 1s pair.
    x=.8
    p,w=roots_legendre(128)
    y=(3+p)/2
    shifted=y-.04*np.sin(pi*(y-1))**2
    assert min(shifted)>1 and max(shifted-y)<0
    radial=2*pi*y*y*w*np.exp(-2*y)/pi

    def angular(y):
        return .5*(1/np.sqrt(x*x+y[:,None]**2-2*x*y[:,None]*p))@w

    # Both spins and both factors of the normalized 1s density.
    direct=np.exp(-2*x)/pi*(radial@(angular(shifted)-angular(y)))
    newton=np.exp(-2*x)/pi*(radial@(1/shifted-1/y))
    assert direct>0 and abs(direct-newton)<1.e-13
    print(f"Inward exterior layer at interior radius 0.8, exchange gain = {direct:.9e}")


def trial(eps,n):
    # On r=1+x, 0<x<1, t'=1-eps+eps*beta with integral beta=1.
    # At eps=1 the upper half is mapped to a point and has zero density.
    nodes,weights=roots_legendre(n)
    x=np.concatenate(((nodes+1)/4,(nodes+3)/4))
    w=np.tile(weights/4,2)*4*pi
    r=1+x
    z=np.minimum(x,.5)
    beta=np.where(x<.5,(16/3)*np.sin(2*pi*x)**4,0.)
    dbeta=np.where(x<.5,(128*pi/3)*np.sin(2*pi*x)**3*np.cos(2*pi*x),0.)
    cum=(16/3)*(.375*z-np.sin(4*pi*z)/(8*pi)+np.sin(8*pi*z)/(64*pi))
    t=1+(1-eps)*x+eps*cum
    a=1-eps+eps*beta
    da=eps*dbeta
    b=t/r
    jac=a*b*b
    sqrtj=b*np.sqrt(a)
    dsqrt=(a-b)/r*np.sqrt(a)+.5*b*np.divide(
        da,np.sqrt(a),out=np.zeros_like(da),where=a>0)
    eta=np.sin(pi*x)**2
    deta=pi*np.sin(2*pi*x)
    grad=deta*sqrtj+eta*dsqrt
    q=lambda y:2*np.exp(-2*y)/pi
    density=jac*q(t)
    if eps==1:
        assert np.all(density[n:]==0)
    mass_gap=abs(w@(r*r*(density-q(r))))
    direct=w@(r*r*(.5*q(t)*(grad-eta*sqrtj*a)**2-
                   eta**2*(density/r-.5*q(r))))
    # Expand the kinetic product and integrate the displaced Laplacian
    # by parts once in the original radial variable.
    residue=.5*q(t)*grad**2-eta*sqrtj*grad*a*q(t)
    left=eta**2*(-.5*jac*q(t)+.5*q(r))
    stress=.5*eta**2*jac*(a**2-1)*q(t)
    potential=eta**2*jac*q(t)*(1/t-1/r)
    integrated=eta*deta*t*t*q(t)
    expanded=w@(r*r*(residue+left+stress+potential)+integrated)
    # An oscillatory error e(y)=sin(7y)/y^2 tests the displaced primitive.
    displaced=w@(eta**2*(a*np.sin(7*t)-np.sin(7*r)))
    primitive=w@(2*eta*deta*(np.cos(7*t)-np.cos(7*r))/7)
    # Separate screened field U=-r^(-4)/2, q0=r^(-6)/(3 pi^2).
    q0=lambda y:y**(-6)/(3*pi*pi)
    e0=lambda y:-q0(y)*y**(-4)/5
    tf1=jac*e0(t)-e0(r)
    tf2=-.5*jac*(a*a+2*b*b-3)*e0(t)
    tf3=.5*jac*q0(t)*(t**(-4)-r**(-4))
    tf=w@(r*r*eta**2*(tf1+tf2+tf3))
    assert direct>0 and tf>0 and mass_gap<1.e-9
    assert abs(direct-expanded)<1.e-9 and abs(primitive-displaced)<1.e-9
    return np.array([direct,tf/eps**2,mass_gap,
                     abs(direct-expanded),abs(primitive-displaced)])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate transport.csv")
    args=parser.parse_args()
    signed_energy()
    paired_balls()
    inward_layer()
    print("eps          exact_1s_D   TF/eps^2      mass_gap   energy_gap primitive_gap")
    rows=[]
    for j in range(12):
        eps=2.**(-j)
        fine=trial(eps,180)
        coarse=trial(eps,104)
        ref=max(abs(fine-coarse))
        assert ref<1.e-7
        d,tf,mass,energy,primitive=fine
        rows.append(dict(epsilon=eps,one_s_excess=d,TF_quadratic=tf,
                         mass_gap=mass,energy_gap=energy,
                         primitive_gap=primitive,refinement=ref))
        print(f"{eps:<12g} {d:.7f}    {tf:.8f}     "
              f"{mass:.3e}  {energy:.3e}  {primitive:.3e}")
    ratio=rows[-1]["TF_quadratic"]/rows[-2]["TF_quadratic"]
    assert abs(ratio-1)<.01
    if args.write:
        with TABLE.open("w",encoding="utf-8",newline="") as fp:
            writer=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k:f"{v:.14e}" for k,v in row.items()})
        print(f"Wrote {len(rows)} rows.")
    else:
        with TABLE.open(encoding="utf-8",newline="") as fp:
            data=csv.DictReader(fp)
            assert data.fieldnames==list(rows[0])
            prev=list(data)
        assert len(prev)==len(rows)
        for a,b in zip(prev,rows):
            for k,v in b.items():
                assert np.isclose(float(a[k]),v,atol=2.e-8,rtol=1.e-7)
        print(f"Checked {len(rows)} rows of transport.csv.")
    print("PASS. The checks do not verify any atomic exterior hypothesis.")


if __name__=="__main__":
    main()
