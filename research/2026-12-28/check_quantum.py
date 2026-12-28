#!/usr/bin/env python3
"""A negative-shell check on the positive-continuum Coulomb calculation.

No precomputed spectral data, orbit integration or asymptotic fitting enters
the exchange integral. See the accompanying note for the normalizations.
The compressed tail, quadrature and rounding errors are numerical estimates.
"""
from __future__ import annotations
import argparse
import csv
import math
import os
import pathlib
import sys
from functools import lru_cache

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

import mpmath as mp
import numpy as np
import scipy
from scipy.special import eval_genlaguerre, eval_laguerre
from numpy.polynomial.chebyshev import chebvander
from numpy.polynomial.legendre import leggauss

PI = math.pi
K = math.sqrt(2.0)
TARGET = 7/(96*PI**3)
ROOT = pathlib.Path(__file__).resolve().parent


def require(value, msg):
    if not value:
        raise ArithmeticError(msg)


@lru_cache(maxsize=None)
def moments(N, degree):
    """N^2 sum_{n>N} n^-3 T_j(2 N^2/n^2-1), computed from Hurwitz zeta."""
    with mp.workdps(50 + degree):
        a = mp.mpf(N)
        raw = []
        # Scale before summing. The periodic Bernoulli remainder is at most
        # the magnitude of the last displayed Euler--Maclaurin term here.
        for j in range(degree):
            s = 3 + 2*j
            value = mp.mpf(1)/(s-1) - 1/(2*a)
            for ell in range(1,33):
                term = mp.bernoulli(2*ell) * mp.rf(s,2*ell-1)/(mp.factorial(2*ell)*a**(2*ell))
                value += term
            require(abs(term)*mp.mpf(6)**degree < mp.mpf("1e-28"), "moment remainder")
            raw.append(value)
        p, q = [1], [-1,2]
        vals = []
        for _ in range(degree):
            vals.append(float(mp.fsum(c*x for c,x in zip(p,raw))))
            diff = [0]*(len(q)+1)
            for j,c in enumerate(q):
                diff[j] -= 2*c
                diff[j+1] += 4*c
            for j,c in enumerate(p):
                diff[j] -= c
            p, q = q, diff
        return np.array(vals)


@lru_cache(maxsize=None)
def nodes(N, degree):
    """Retain n<=N exactly. Reduce the remaining positive measure to shells."""
    j = np.arange(2*degree)+0.5
    more = np.unique(np.maximum(N+1,np.rint(N/np.cos(PI*j/(4*degree))).astype(int)))
    exact = moments(N, degree)
    V = chebvander(2*(N/more)**2-1, degree-1).T
    weights = np.linalg.lstsq(V, exact, rcond=1.e-14)[0]
    require(np.max(abs(V @ weights - exact)) < 1.e-12, "tail moment fit")
    require(np.sum(abs(weights)) < 2.0, "unstable tail rule")
    low = np.arange(1,N+1)
    return np.r_[low,more], np.r_[1.0/low.astype(float)**3, weights/N**2]


def radial(w, ns):
    """Regular Laguerre solution A and its derivative B for physical shells."""
    w = np.atleast_1d(w).astype(float)
    x = w[:,None]/ns
    # The radius-1/2 generating-function contour gives
    # |exp(-x/2) L_j(x)| <= 2 exp(j log(2)-x/6) for 0<=j<=n.
    i,j = np.nonzero(x < 6*(math.log(2)*ns+48))
    arg, n = x[i,j], ns[j]
    require(arg.max() < 1350, "increase floating-point dynamic range")
    expo = np.exp(-arg/2)
    A = np.zeros_like(x)
    B = np.zeros_like(x)
    A[i,j] = (arg*expo)*eval_genlaguerre(n-1, 1, arg)
    B[i,j] = expo*eval_laguerre(n-1,arg) - A[i,j]/(2*n)
    require(np.isfinite(A).all() and np.isfinite(B).all(), "Laguerre overflow")
    return A, B


def density(inv_h, ns, weights):
    w = 2*inv_h**2
    A,B = radial([w], ns)
    return float((B*B+(1/w-1/(4*ns.astype(float)**2))*A*A)[0] @ weights)*inv_h**3/PI


def kernel(u, v, inv_h, ns, weights):
    """pi times the nuclear-coordinate one-spin projector, focal arguments."""
    U, V = inv_h**2*np.atleast_1d(u), inv_h**2*np.atleast_1d(v)
    A, B = radial(U, ns)
    C, D = radial(V, ns)
    return ((B*weights) @ C.T - (A*weights) @ D.T)/(V[None,:]-U[:,None])


def density_prediction(inv_h):
    phase = 4*K*inv_h
    direct = -1/(48*PI**2*K**3)
    returning = -3*math.sin(phase)/(4*PI**2*2**2.5)
    return direct + returning


def branch_check(inv_h, u, v, ns, weights):
    exact = inv_h**5/PI * kernel([u],[v],inv_h,ns,weights)[0,0]
    t = (v-u)/2
    a = (v/u)**0.25
    td, tr = (v**1.5-u**1.5)/6, (v**1.5+u**1.5)/6
    d = -0.5*(a+1/a)*math.cos(2*inv_h*(math.sqrt(v)-math.sqrt(u)))/td
    r = -0.5*(a-1/a)*math.sin(2*inv_h*(math.sqrt(v)+math.sqrt(u)))/tr
    return exact, d/(2*PI**2*t), r/(2*PI**2*t)


def panel_rule(low, high, inv_h, order):
    count = math.ceil((high-low)*inv_h/2)
    x,w = leggauss(order)
    step = (high-low)/count
    points = low+step*(np.arange(count)[:,None]+(1+x[None,:])/2)
    return points.ravel(),np.tile(w,count)*step/2


def exchange(inv_h, outer, N, degree, order):
    """p in [0,1], q in [1,outer], with u=2p^2, v=2q^2 and distance q^2-p^2."""
    ns,weights = nodes(N,degree)
    dens = density(inv_h,ns,weights)
    p,wp = panel_rule(0.,1.,inv_h,order)
    q,wq = panel_rule(1.,outer,inv_h,order)
    W = kernel(2*p*p,2*q*q,inv_h,ns,weights)
    P,Q = p[:,None],q[None,:]
    mass = 16*inv_h**10/PI * (P*P+Q*Q-1)*(P*wp[:,None])*(Q*wq[None,:]) * W**2
    norm = float(np.sum(mass*(Q*Q-P*P)))
    X = float(mass.sum())
    LDA = 0.75*(3/PI)**(1/3)*(2*dens)**(4/3)*inv_h**2
    missing_mass = dens*inv_h - norm
    require(missing_mass > 0, "negative missing row mass")
    upper_gap = missing_mass/(outer*outer-1)
    return X-LDA, upper_gap, missing_mass, X, LDA


def branch_rows():
    rows = []
    q0 = K**3/(6*PI**2)
    for j in (28,57,112,225,448):
        inv_h = (j+0.37)*PI/(4*K)
        ns, weights = nodes(150+math.ceil(6*inv_h),28)
        diag = (density(inv_h, ns, weights)-q0)*inv_h**2
        predicted = density_prediction(inv_h)
        for u,v in ((0.18,3.2), (0.62,4.48), (1.16,2.76)):
            exact, direct, returning = branch_check(inv_h,u,v,ns,weights)
            rows.append(dict(inv_h=inv_h, u=u, v=v, scaled_diagonal=diag,
                diagonal_prediction=predicted, exact_hP=exact, direct=direct,
                returning=returning, error=exact-direct-returning))
        require(abs(diag-predicted) < 0.06/inv_h, "diagonal discrepancy")
    return rows


def matched_rows():
    rows = []
    for j in (24,48,96,120):
        for jj in (j,j+1):
            m = jj*PI/(4*K)
            low = (128+math.ceil(7*m),24,10)
            high = (130+math.ceil(9*m),32,14)
            trial = exchange(m,5.,*low)
            diff, bound, missing, X, L = exchange(m,5.,*high)
            gap = abs(diff-trial[0])
            sign = 1 if jj%2==0 else -1
            predicted = TARGET + sign*3*math.log(m)/(2*PI**3*2**3.5*m)
            rows.append(dict(phase_pi=jj, inv_h=m, shell_N=high[0],
                exchange_cut=X, lda=L, difference_cut=diff,
                row_mass_outside=missing, tail_estimate=bound,
                refinement_gap=gap, first_term=TARGET, two_terms=predicted,
                scaled_after_two=m*(diff-predicted)))
            print(f"  phase {jj:3d} pi    1/h {m:9.5f}    Xcut-L {diff:.10f}"
                  f"    tail <= {bound:.3g}*    two terms {predicted:.10f}"
                  f"    refinement {gap:.2g}", flush=True)
            require(gap < 5.e-6, "insufficient shell or panel refinement")
            require(0.0 < bound < 2.0e-5, "outer truncation")
    return rows


def save_or_compare(name,rows,write):
    p = ROOT/name
    if write:
        with p.open("w",encoding="ascii",newline="") as f:
            wr = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    with p.open(encoding="ascii",newline="") as f:
        old = list(csv.DictReader(f))
    require(len(rows)==len(old), f"row count {name}")
    for i,(a,b) in enumerate(zip(rows,old),1):
        require(list(a)==list(b), f"fields {name}")
        for k,v in a.items():
            tol = 4e-6 if k in ("scaled_diagonal","exact_hP","error") else 5.e-7
            if k == "scaled_after_two":
                tol = 5e-5
            require(math.isclose(float(v),float(b[k]),rel_tol=1.e-10,abs_tol=tol),
                    f"{name} row {i}, column {k}")
    print(f"PASS {name}, {len(rows)} rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="replace both CSV tables")
    parser.add_argument("--branches-only",action="store_true",help="skip exchange quadrature")
    args = parser.parse_args()
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, SciPy {scipy.__version__}, mpmath {mp.__version__}")
    print(f"Leading normalized defect {TARGET:.13g}")
    print(f"Logarithmic amplitude {3/(2*PI**3*2**3.5):.13g}")
    b = branch_rows()
    save_or_compare("kernel.csv",b,args.write)
    for j in range(0,len(b),3):
        a = b[j:j+3]
        print("  1/h %.5f, diagonal residual %+.3g, max |hP - both| %.3g, max |hP - direct| %.3g"
              %(a[0]["inv_h"],a[0]["scaled_diagonal"]-a[0]["diagonal_prediction"],
                max(abs(u["error"]) for u in a),max(abs(u["exact_hP"]-u["direct"]) for u in a)))
    if args.branches_only:
        return
    print("Paired phases chosen before summation. The upper focal radius is q=5.")
    rows = matched_rows()
    save_or_compare("exchange.csv",rows,args.write)
    for i in range(0,len(rows),2):
        a,b = rows[i:i+2]
        denom = a["two_terms"]-b["two_terms"]
        lo = (a["difference_cut"]-b["difference_cut"]-b["tail_estimate"])/denom
        hi = (a["difference_cut"]+a["tail_estimate"]-b["difference_cut"])/denom
        require(denom>0 and lo>0, "phase comparison has wrong sign")
        print(f"  phases {a['phase_pi']}/{b['phase_pi']}    contrast / predicted contrast"
              f"    {lo:.6f} to {hi:.6f}*")
    print("* Tail inequalities are exact for exact integrals. These are numerical substitutions.")
    print("No interval certification of the quadrature or of the large-radius asymptotics.")


if __name__=="__main__":
    main()
