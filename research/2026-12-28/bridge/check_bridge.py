"""Independent algebraic and numerical checks for Constrained-Nuclear-Bridge.

Run python -B check_bridge.py to compare against polygon.csv. Pass --write
to regenerate that table. Uses NumPy and SymPy. All probability identities
are checked using fractions. Finite spectral examples use floating point.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from math import fsum, isclose, pi, sin, sqrt
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import sympy as sp

FILE = Path(__file__).resolve().parent / "polygon.csv"


def exponents():
    h,t,x = sp.symbols("h tau x", positive=True)
    R,Z = h**(-2), h**(-3) * t**(-6)
    eps = Z**(-sp.Rational(2,3))*R
    e = R*Z**(-sp.Rational(1,3))
    a = h*t
    s = R*(h/a)**sp.Rational(2,3)
    identities = [
        (eps, t**4), (e,t**2/h), (a/R, s**(-sp.Rational(3,2))),
        (s*Z**(-sp.Rational(2,3)), eps**sp.Rational(5,6)),
        (1/(Z*h**3), eps**sp.Rational(3,2)),
        (R*(R/s)**sp.Rational(3,2), h**(-3)*a),
        (h**(-3)*a, e/a), (h**2*e/a,t),
        (h*h*h**(-sp.Rational(3,2))*sp.sqrt(x)*sp.sqrt(e/x),t),
        (h*sp.sqrt(x*h)*h**(-sp.Rational(3,2))*sp.sqrt(e/x),t/sp.sqrt(h)),
        (h*sp.sqrt(x)*h**(-sp.Rational(3,2))*sp.sqrt(e/x),t/h),
        (a/R, Z**(-sp.Rational(1,6))*R**(-sp.Rational(5,4))),
    ]
    for l,r in identities:
        assert sp.simplify(l-r) == 0
    z = sp.Symbol("z", positive=True)
    g = sp.sin(z)/z**2
    rhs = sp.sin(z)/z**4-sp.cos(z)/z**3
    assert sp.simplify((sp.diff(g,z,2)+g+2*sp.diff(g,z)/z)/2-rhs) == 0
    k = sp.Symbol("k", positive=True)
    assert sp.limit(x*k**2*g.subs(z,k*x/h)/(2*sp.pi**2*h**3),x,0)==k/(2*sp.pi**2*h**2)
    # Total power of L at the three illustrative cutoffs and at the outer one.
    assert [F(3)-i*j for i,j in [(F(3,2),3),(F(1,2),8),(F(3,4),6),
                                  (F(1,8),32)]]==[F(-3,2),-1,F(-3,2),-1]
    print(f"Exact algebra: {len(identities)} scale identities, 2 radial identities, 4 cutoff powers.")


def dyadic():
    # Worst-case scalar majorants in the local transfer from Kbar to K.
    # A negative side bounded below by 1 is used for the dimensionless sums.
    max_diag=max_fixed=max_tail=0.
    for n in [3,6,12,24,48,72]:
        d=2.**(-n)
        bands=[(-1,2.**k) for k in range(-n,1)]
        bands.extend((1,2.**k) for k in range(-n,161))
        def b(q):
            return q**(.5 if q<=1 else .75)
        def block(s,u,q,v):
            return d*d/(s*q) if u==v else d/max(s,q)
        diag=0.
        for u,s in bands:
            inner=fsum(b(q)*block(s,u,q,v) for v,q in bands)
            diag+=b(s)*inner
            base=d/sqrt(s) if s<=1 else d/s
            max_fixed=max(max_fixed,inner/base)
        max_diag=max(max_diag,diag/((1+n)*d))
        tail=fsum(b(q)*d/q for _,q in bands)
        max_tail=max(max_tail,tail/sqrt(d))
    assert max_diag < 22 and max_fixed < 24 and max_tail < 20
    print("Scalar dyadic sums, 6 initial widths and positive tail to 2^160:")
    print(f"  diagonal/(d*(1+n)) <= {max_diag:.6g}, fixed-output ratio <= {max_fixed:.6g}, one-sided ratio <= {max_tail:.6g}")


def spectral():
    rng = np.random.default_rng(18_101)
    err=ratio=0.
    for rep in range(96):
        n=10+(rep%6)
        def hermitian():
            z=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
            return (z+z.conj().T)/2
        K=hermitian()
        values,U=np.linalg.eigh(K)
        values[n//2] = 0.
        # Force particles, holes and a zero level, with no regularity at zero.
        values[:n//2]=-np.geomspace(15,.012,n//2)
        values[n//2+1:]=np.geomspace(.003,23,n-n//2-1)
        K=(U*values)@U.conj().T
        Q=U[:, :n//2]@U[:, :n//2].conj().T
        J=np.eye(n)-Q
        V=np.linalg.eigh(hermitian())[1]
        G=(V*rng.uniform(.01,.99,size=n))@V.conj().T
        S=Q@(np.eye(n)-G)@Q+J@G@J
        err=max(err,np.linalg.norm(S-((G-Q)@(G-Q)+G@(np.eye(n)-G))))
        absK=(U*abs(values))@U.conj().T
        err=max(err,abs(np.trace(absK@S)-np.trace(K@(G-Q))))
        assert np.linalg.eigvalsh(S).min()>=-1e-12
        assert np.linalg.eigvalsh(S).max()<1.+1e-12
        B=hermitian()
        T=-(B@K+K@B)/2
        E=T+B@K
        err=max(err,np.linalg.norm(K@B-B@K-E.conj().T+E))
        phi=np.diag(rng.uniform(-1.,1.,size=n))
        C=phi@B
        mat=U.conj().T@C@U
        comm=U.conj().T@(K@C-C@K)@U
        i=n//2
        gap=values[i+1]-values[i-1]
        for rows,cols in [(slice(None,i),slice(i+1,None)),(slice(i+1,None),slice(None,i))]:
            for norm in ("fro",2):
                rat=gap*np.linalg.norm(mat[rows,cols],ord=norm)/np.linalg.norm(comm[rows,cols],ord=norm)
                ratio=max(ratio,rat)
    assert err<5e-11 and ratio<1.+1e-11
    print(f"Complex finite spectra: 96 tests, max residual {err:.4e}, elementary gap ratio {ratio:.4e}.")


def round_exact(prob):
    """Round preserving pairwise conditional means along the feasible segment."""
    dist={tuple(prob):F(1)}
    while True:
        changed=False
        out={}
        for key,mass in dist.items():
            ids=[j for j,p in enumerate(key) if 0<p<1]
            if not ids:
                out[key]=out.get(key,0)+mass
                continue
            changed=True
            assert len(ids)>=2
            i,j=ids[:2]
            left=min(key[i],1-key[j])
            right=min(key[j],1-key[i])
            for shift,weight in [(-left,right/(left+right)),(right,left/(left+right))]:
                new=list(key)
                new[i]+=shift
                new[j]-=shift
                k=tuple(new)
                out[k]=out.get(k,0)+mass*weight
        dist=out
        if not changed:break
    assert sum(dist.values())==1
    assert all(sum(key)==sum(prob) for key in dist)
    assert all(sum(key[i]*p for key,p in dist.items())==prob[i] for i in range(len(prob)))
    # c_ij = p_i p_j - E(X_i X_j)
    c=[[F() for _ in prob] for _ in prob]
    for key,weight in dist.items():
        occupied=[i for i,k in enumerate(key) if k]
        for i,j in combinations(occupied,2):
            c[i][j]+=weight
    for i,j in combinations(range(len(prob)),2):
        val=prob[i]*prob[j]-c[i][j]
        assert val>=0
        c[i][j]=c[j][i]=val
    for i,p in enumerate(prob):
        assert sum(c[i])==p*(1-p)
    return dist,c


def cases():
    rng=np.random.default_rng(18_102)
    count=0
    for n in range(4,12):
        for trial in range(4):
            # Convex combination of fixed-number occupation patterns.
            count+=1
            k=n//2
            mat=np.zeros((7,n),dtype=int)
            for row in mat:
                row[rng.choice(n,size=k,replace=False)]=1
            weights=rng.integers(1,12,size=7)
            probs=[F(int(x),int(weights.sum())) for x in weights@mat]
            round_exact(probs)
    print(f"Exact rational rounding: {count} asymmetric inputs, correct marginals, count and pair rows.")


def polygon():
    rows=[]
    p=F(2,5)
    d=p*(1-p)
    scanned=0
    for n in range(2,10):
        num=2*n
        b=[0.]+[1/(2*sin(pi*j/num)) for j in range(1,num)]
        assert min(b[k+1]+b[k-1]-2*b[k] for k in range(2,num-1))>0
        def energy(sites):
            return fsum(b[j-i] for i,j in combinations(sites,2))
        even=tuple(range(0,num,2))
        odd=tuple(range(1,num,2))
        optimum=energy(even)
        found=[]
        runners=[]
        for sites in combinations(range(num),n):
            scanned+=1
            e=energy(sites)
            if abs(e-optimum)<1.e-10:
                found.append(sites)
            else:
                assert e>optimum+1.e-10
                runners.append(e)
        assert set(found)=={even,odd}
        probs=[p,1-p]*n
        law,c=round_exact(probs)
        assert len(law)==2**n
        rounded=fsum(float(w)*energy([i for i,t in enumerate(key) if t])
                     for key,w in law.items())
        alternating=fsum(float(d)*(b[2*(j-i)-1]+b[2*(j-i)+1]-2*b[2*(j-i)])
                         for i,j in combinations(range(n),2))
        assert rounded>optimum
        assert isclose(rounded-optimum,alternating,abs_tol=2.e-12)
        mean_fock_pair=fsum(float(probs[i]*probs[j])*b[j-i] for i,j in combinations(range(num),2))
        assert isclose(mean_fock_pair-rounded,fsum(float(c[i][j])*b[j-i]
                       for i,j in combinations(range(num),2)),abs_tol=2.e-12)
        signed_row=sum(d if j%2 else -d for j in range(1,num))
        abs_row=sum(abs(d if j%2 else -d) for j in range(1,num))
        assert signed_row==d and abs_row==(2*n-1)*d
        rows.append([n,len(law),2*n-1,optimum,min(runners)-optimum,
                     rounded-optimum,mean_fock_pair-rounded])
    print(f"Polygon: {scanned} distinct-site configurations. Exactly two minimizers at each N=2,...,9.")
    print("  N    abs row/d     rounded minus minimum")
    for n,_,ratio,_,_,delta,_ in rows:
        print(f"  {n:1d}    {ratio:9d}     {delta:.9f}")
    return rows


def coherent():
    worst=0.
    for q in [F(1,2),F(1,8),F(1,1000),F(1,10**6)]:
        d=float(q*(1-q))
        mat=2*np.array([[-d,-sqrt(d)],[-sqrt(d),-d]])
        ratio=(float(abs(np.linalg.eigvalsh(mat)).sum())+8*d)/(4*d)
        assert isclose(ratio,2+1/sqrt(d),rel_tol=1.e-13)
        worst=max(worst,ratio)
    print(f"Coherent two-particle example: 4 occupation tails, maximum trace ratio {worst:.5f}.")


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate the polygon CSV")
    args=parser.parse_args()
    exponents()
    dyadic()
    spectral()
    cases()
    rows=polygon()
    coherent()
    names=["N","rounded_support","absolute_row_ratio","minimum","next_distinct_gap",
           "rounded_minus_minimum","fock_pair_minus_rounded"]
    if args.write:
        with FILE.open("w",newline="",encoding="utf-8") as fp:
            writer=csv.writer(fp,lineterminator="\n")
            writer.writerow(names)
            for row in rows:
                writer.writerow(row[:3]+[f"{x:.14e}" for x in row[3:]])
        print("Wrote polygon.csv.")
    else:
        with FILE.open(encoding="utf-8",newline="") as fp:
            reader=csv.reader(fp)
            assert next(reader)==names
            table=list(reader)
        assert len(table)==len(rows)
        for env,got in zip(table,rows):
            assert len(env)==len(got)
            for a,b in zip(env,got):
                assert isclose(float(a),b,abs_tol=2.e-12,rel_tol=1.e-13)
        print("Checked all entries of polygon.csv.")
    print("PASS. None of these finite checks certifies a uniform analytic estimate.")


if __name__=="__main__":
    main()
