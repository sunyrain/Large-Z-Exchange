"""Offline checks for Spatial-Exchange-Limit.

Integrate the neutral Thomas-Fermi equation on its stable branch, compare
the radial flux with direct density quadrature, and test the local
particle-hole identities on noncommuting matrices. No total coefficient
is estimated from finite atoms.
"""
from __future__ import annotations
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
import csv
from math import exp, log, pi, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad

TABLE = Path(__file__).resolve().parent/"spatial.csv"
RADII = (1/16, 1/4, 1., 4., 16., 64., 256., 1024.)
A = .5*(3*pi/4)**(2/3)


def orbit(delta, duration, tolerance):
    # Coordinates p=-d log chi/d log x, v=x^(3/2)*sqrt(chi).
    # Time T here can differ from log x by a constant until normalization.
    # Use w=log v-3T/2 to avoid subtracting small v near the origin.
    rate = (sqrt(73)-7)/2
    initial = (3-delta, log(12-(7+rate)*delta))

    def rhs(t, y):
        p,w = y
        return p+p*p-exp(w+1.5*t), -.5*p

    ivp = solve_ivp(rhs,(0.,-duration),initial,method="DOP853",
                    dense_output=True,rtol=tolerance,atol=tolerance*.01,
                    max_step=.15)
    assert ivp.success
    w0 = ivp.y[1,-1]
    shift = 2*w0/3
    low = -duration+shift
    assert low < -25 and log(2*max(RADII)/A)<shift

    def data(t):
        # t=log x where x is the dimensionless TF radius, s=a*x.
        assert low-1.e-12<=t<=shift
        p,w = ivp.sol(t-shift)
        chi = exp(2*(w-w0))
        v = exp(1.5*t+w-w0)
        # m=1-chi+x chi'; dm/d(log x)=v*chi.
        return 1-(1+p)*chi, v*chi, chi

    # Independent high-radius flux check and the omitted short interval.
    assert abs(data(low)[0])<1.e-10
    assert abs(data(shift)[0]-1)<1.e-9
    return low,data


def cutoff(y):
    if y<=1:
        return 1.,0.
    if y>=2:
        return 0.,0.
    x = y-1
    logratio = 1/(1-x)-1/x
    e = exp(-abs(logratio))
    val = e/(1+e) if logratio >= 0 else 1/(1+e)
    return val, -e/(1+e)**2*((1-x)**(-2)+x**(-2))


def integrate(fn,a,b):
    return quad(fn,a,b,epsabs=2.e-12,epsrel=2.e-12,limit=220)[0]


def evaluate(low, data):
    rows = []
    for k in RADII:
        start = log(k/A)
        end = start+log(2)
        mass = integrate(lambda t: data(t)[1],low,start)
        mass += integrate(lambda t: cutoff(exp(t-start))[0]*data(t)[1],start,end)
        flux = integrate(lambda t: -exp(t-start)*cutoff(exp(t-start))[1]*
                         data(t)[0],start,end)
        sharp = data(start)[0]
        assert 0<sharp<mass<1
        assert abs(flux-mass)<1.e-8
        rows.append(dict(radius=k,sharp_tf_mass=sharp,smooth_tf_mass=mass,
                         flux_mass=flux,flux_difference=abs(mass-flux),
                         spatial_value=21-4*mass))
    return rows


def matrices():
    rng = np.random.default_rng(362674)
    maximum = 0.

    def trace(A):
        value = np.trace(A)
        assert abs(value.imag)<2.e-11
        return value.real

    def unitary(n):
        return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]

    for j in range(80):
        n = 8+j%9
        U = unitary(n)
        E = np.linspace(-2.,3.,n)
        if j%2==0:
            E[n//2]=0.
        H = (U*E)@U.conj().T
        P = (U*(E<0))@U.conj().T
        absH = (U*np.abs(E))@U.conj().T
        R = np.eye(n)-P
        V = unitary(n)
        G = (V*rng.random(n))@V.conj().T
        C = np.diag(np.cos(np.linspace(0,pi/2,n)))
        S = np.diag(np.sin(np.linspace(0,pi/2,n)))
        glue = C@G@C+S@P@S
        assert np.linalg.eigvalsh(glue).min()>-1.e-12
        assert np.linalg.eigvalsh(glue).max()<1+1.e-12
        part = R@C@G@C@R
        hole = P@C@(np.eye(n)-G)@C@P
        D = trace(H@C@G@C-H@P@C@C)
        D2 = trace(H@S@P@S-H@P@S@S)
        assert D>-1.e-12 and D2>-1.e-12
        tests = [D-trace(absH@(part+hole)),
                 trace(C@C@(P-G))-trace(hole-part),
                 trace(H@(glue-P))-D-D2,
                 trace(part+hole)-np.linalg.norm(G@C-C@P)**2-
                 trace(C@(G-G@G)@C),
                 np.linalg.norm(P@C-C@P)**2-2*np.linalg.norm(R@C@P)**2]
        maximum = max(maximum,max(abs(t) for t in tests))
    assert maximum<1.e-11
    print(f"80 complex matrix checks, maximum absolute identity error = {maximum:.3e}")


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate spatial.csv")
    args=parser.parse_args()
    matrices()
    coarse=evaluate(*orbit(1.e-6,65.,1.e-11))
    fine=evaluate(*orbit(1.e-8,75.,2.e-13))
    print("Smooth test of the signed limiting law, dimensionless TF radius.")
    print("R          sharp_mass     smooth_mass    21-4m          flux_gap    refinement")
    for a,b in zip(coarse,fine):
        refinement = max(abs(b[key]-a[key]) for key in ("sharp_tf_mass","smooth_tf_mass"))
        assert refinement<2.e-8
        b["refinement"]=refinement
        print(f"{b['radius']:<10g} {b['sharp_tf_mass']:.9f}    "
              f"{b['smooth_tf_mass']:.9f}   {b['spatial_value']:.9f}   "
              f"{b['flux_difference']:.3e}   {refinement:.3e}")
    if args.write:
        with TABLE.open("w",encoding="utf-8",newline="") as fp:
            writer=csv.DictWriter(fp,fieldnames=list(fine[0]),lineterminator="\n")
            writer.writeheader()
            for row in fine:
                writer.writerow({k:f"{v:.14e}" for k,v in row.items()})
        print(f"Wrote {len(fine)} rows.")
    else:
        with TABLE.open(encoding="utf-8",newline="") as fp:
            data=csv.DictReader(fp)
            assert data.fieldnames==list(fine[0])
            rows=list(data)
        assert len(rows)==len(fine)
        for a,b in zip(rows,fine):
            for k,v in b.items():
                assert abs(float(a[k])-v)<5.e-9
        print(f"Checked {len(fine)} rows of spatial.csv.")
    print("PASS. These tests do not establish the spatial convergence theorem.")


if __name__=="__main__":
    main()
