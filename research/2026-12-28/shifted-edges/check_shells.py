"""Direct quadrature of finite filled Coulomb shells.

Units and one-spin normalization are those of Shifted-Coulomb-Shells.tex.
The integral keeps both exchange endpoints without using any continuum
or semiclassical approximation. The only analytical substitutions are
the exact Laguerre expression and a change to focal coordinates.
"""
from __future__ import annotations

import argparse
import csv
from math import pi, sqrt, ceil
from pathlib import Path
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import eval_genlaguerre
from numpy.polynomial.legendre import leggauss

TABLE = Path(__file__).resolve().parent / "shells.csv"
NS = (4, 8, 16, 32, 48, 64, 96, 128, 192, 256)


def scaled_laguerre(k, alpha, x):
    """exp(-x/2) times L_k^alpha(x), scaled separately on the high tail."""
    result = np.zeros_like(x)
    lower = (x < 1200.)
    low = x[lower]
    result[lower] = np.exp(-low/2) * eval_genlaguerre(k, alpha, low)
    if np.all(lower):
        return result
    y = x[~lower]
    # With the common factor exp(-y/4), the recurrence avoids overflow
    # even on the widened test range of y up to 2100.
    scale = np.exp(-y/4)
    a = scale
    b = (1 + alpha - y)*scale
    for j in range(1, k):
        a,b = b, ((2*j+alpha+1-y)*b - (j+alpha)*a)/(j+1)
    result[~lower] = scale * (a if k == 0 else b)
    return result


def ab(n, h, w, cap):
    # The large-X tail is cut independently of the outer v quadrature.
    x = w/(n*h*h)
    mask = x < cap
    xx = x[mask]
    a,b = np.zeros_like(w),np.zeros_like(w)
    f = scaled_laguerre(n-1, 1, xx)/n
    a[mask] = w[mask]*f
    b[mask] = scaled_laguerre(n-1, 0, xx) - xx*f/2
    return a,b


def compute(N, h, r=1., order=16, step=3., tail=140., cap=1500.):
    def grid(a,b):
        panels = ceil((sqrt(b)-sqrt(a))/(h*step))
        assert panels > 0
        width = (sqrt(b)-sqrt(a))/panels
        node,w = leggauss(order)
        q = (sqrt(a)+width*(np.arange(panels)[:,None]+(node+1)/2)).reshape(-1)
        return q*q, q*width*np.tile(w,panels)

    upper = N*h*h*(8*N+tail)
    u,wu = grid(0.,2*r)
    v,wv = grid(2*r,upper)
    uv = np.r_[2*r,u,v]
    aa,bb = [],[]
    dens = 0.
    for n in range(1,N+1):
        a,b = ab(n,h,uv,cap)
        energy = -1/(2*h*h*n*n)
        coeff = 1/(pi*h**3*n**3)
        dens += coeff*(b[0]**2+(1/(2*r)+energy/2)*a[0]**2/h**2)
        aa.append(a[1:]*sqrt(coeff))
        bb.append(b[1:]*sqrt(coeff))
    A,B = np.array(aa),np.array(bb)
    U = len(u)
    exchange,mass = 0.,0.
    for j in range(0,len(v),256):
        y = v[j:j+256]
        w = wv[j:j+256]
        d = slice(U+j,U+j+len(y))
        mat = B[:,:U].T @ A[:,d] - A[:,:U].T @ B[:,d]
        mat /= y[None,:]-u[:,None]
        s = (u[:,None]+y[None,:])/2-r
        t = (y[None,:]-u[:,None])/2
        block = s*mat**2
        exchange += wu@(block@w)
        mass += wu@((block*t)@w)
    X = pi*exchange/(r*h**2)
    row = pi*mass/(r*h**3)
    lda = .75*(3/pi)**(1/3)*(2*dens)**(4/3)
    return dens,X,lda,(X-lda)/h**2,abs(row-dens)


def diagonal_independent(N,h,r=1.):
    # The positive sum of squares in parabolic coordinates, one per shell.
    value = 0.
    for n in range(1,N+1):
        x = 2*r/(n*h*h)
        if x >= 1200.:
            assert n < N/6
            continue
        g = np.exp(-x/2)*eval_genlaguerre(np.arange(n),0,x)
        value += (g@g)/(pi*h**3*n**4)
    return value


def check():
    for h,r in [(1.,1.),(.7,1.),(1.2,.6)]:
        q,ex,_,_,mass = compute(1,h,r,order=30,step=1.6,tail=180.)
        exact = np.exp(-2*r/h**2)/(pi*h**3)
        potential = (1-(1+r/h**2)*np.exp(-2*r/h**2))/r
        assert abs(q-exact)<2.e-14
        assert abs(ex-h*exact*potential)<5.e-14
        assert mass<5.e-14
    print("One occupied shell: three exact density, potential and row checks.")
    print("N    h             theta/h     h^2 defect    ratio to A   refine       row error")
    rows = []
    for n in NS:
        h = (1/(2*(n+.5)**2))**.375
        theta = 1/(2*h*h*(n+.5)**2)
        assert abs(theta-h**(2/3))<2.e-15
        coarse = compute(n,h,order=14,step=3.,tail=140.,cap=1450.)
        fine = compute(n,h,order=21,step=2.8,tail=210.,cap=2100.)
        q,ex,lda,defect,mass = fine
        density_err = abs(q-diagonal_independent(n,h))
        delta = abs(coarse[3]-defect)
        ratio = defect*96*pi**3/7
        assert np.isfinite(defect)
        assert density_err<1.e-12 and delta<2.e-9 and mass<1.e-11
        rows.append([n,h,theta,q,ex,lda,defect,ratio,delta,mass,density_err])
        print(f"{n:<4d} {h:.7e} {theta/h:8.4f}    {defect:.8f}   {ratio:.6f}    "
              f"{delta:.3e}    {mass:.3e}")
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate shells.csv")
    args = parser.parse_args()
    rows = check()
    names = ["N","h","theta","h3_density","h4_exchange","h4_lda",
             "scaled_defect","ratio","refinement","row_error","density_check"]
    if args.write:
        with TABLE.open("w",newline="",encoding="utf-8") as fp:
            writer = csv.writer(fp,lineterminator="\n")
            writer.writerow(names)
            for row in rows:
                writer.writerow([row[0],*(f"{x:.14e}" for x in row[1:])])
        print("Wrote shells.csv.")
    else:
        with TABLE.open(encoding="utf-8",newline="") as fp:
            reader = csv.reader(fp)
            assert next(reader) == names
            expected = list(reader)
        assert len(expected)==len(rows)
        for a,b in zip(expected,rows):
            assert int(a[0])==b[0] and len(a)==len(b)
            assert np.allclose([float(x) for x in a[1:]],b[1:],atol=2.e-10,rtol=1.e-8)
        print(f"Checked all {len(rows)} rows of shells.csv.")
    print("PASS. Finite quadrature checks do not bound a uniform asymptotic remainder.")


if __name__=="__main__":
    main()
