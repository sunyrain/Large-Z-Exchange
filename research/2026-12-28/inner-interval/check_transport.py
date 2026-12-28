"""Two finite checks for Inner-Coulomb-Interval.

The first evolves exact and weakly screened planar Kepler trajectories, a
parameter derivative and the weighted time integral. The second checks the
one-spin two-time normalization with an independently solvable free kernel.
Neither calculation is a uniform Schrödinger estimate.
"""
from __future__ import annotations

import argparse
import csv
from math import pi, asinh, sqrt, exp
from pathlib import Path
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.integrate import solve_ivp, quad
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parent
EPS = .05
ELLS = (1., .5, .25, .125, .0625, .03125, .015625)


def potential(r):
    """v_b = eps - .5 eps^(3/2) sqrt r. Returns value and two derivatives."""
    a = EPS**1.5/2
    return (EPS-a*sqrt(r), -a/(2*sqrt(r)), a/(4*r**1.5))


def flight(ell, alpha, end, tol):
    v1 = potential(1.)[0]
    start = sqrt(2*(1-alpha*v1)-ell*ell)
    initial = np.array([1.,0.,-start,ell, 0.,0.,v1/start,0., 0.,0.])

    def vector(t, y):
        x = y[:2]
        p = y[2:4]
        X, P = y[4:6], y[6:8]
        r = sqrt(x@x)
        e = x/r
        _,dv,d2v = potential(r)
        g = 1/r**2+alpha*dv
        g2 = -2/r**3+alpha*d2v
        F = -g*e

        # Variation of the full flow at fixed time and fixed ell.
        Fvar = -(g2-g/r)*(X@e)*e - (g/r)*X - dv*e
        dilation = p@p-r*g
        fprime = dilation + alpha*dv*e[0]
        return (p[0],p[1],F[0],F[1],P[0],P[1],Fvar[0],Fvar[1],r**(-1.5),fprime)

    out = solve_ivp(vector, (0.,end), initial, method="DOP853",
                    atol=.02*tol, rtol=tol)
    assert out.success
    Y = out.y
    y = Y[:,-1]
    x = y[:2]
    p = y[2:4]
    r = np.sqrt(np.sum(Y[:2]**2,axis=0))
    e = x/r[-1]
    angular = Y[0]*Y[3]-Y[1]*Y[2]
    energy = np.sum(Y[2:4]**2,axis=0)/2-1/r+alpha*(EPS-.5*EPS**1.5*np.sqrt(r))
    # Cartesian evaluation of F_z=(x-z).a_*, z=(1,0).
    astar = p-np.array([-e[1],e[0]])/ell
    f_direct = (x-np.array([1.,0.]))@astar
    err_f = abs(f_direct-y[9])
    assert np.max(abs(angular-ell)) < 1.e-8
    assert np.max(abs(energy)) < 1.e-5
    assert y[9]>0. and err_f<1.e-5
    return y, float(err_f), float(max(abs(energy)))


def trajectories():
    print("Planar flights from r=1 at fixed angular momentum, eps=0.05.")
    print("ell       log_clock    exact_gap    F_error       tangent_gap   mesh_gap")
    rows = []
    for ell in ELLS:
        a = sqrt(2/ell**2-1)
        end = ell**3*(a+a**3/3)
        exact = np.array([ell**2-1,ell*ell*a])
        # This vector is in the periapsis frame. Rotate the start to (1,0).
        x0, y0 = exact[0], -exact[1]
        final = np.array([x0*exact[0]+y0*exact[1], -y0*exact[0]+x0*exact[1]])
        pure, pF, pE = flight(ell,0.,end,2.e-13)
        clock = 2*sqrt(2)*asinh(a)
        gap = max(abs(pure[8]-clock), np.linalg.norm(final-pure[:2]),
                  abs(pure[9]-2*ell*a))
        assert gap<1.e-5, gap
        y,f1,e1 = flight(ell,.5,end,2.e-13)
        coarse,_,_ = flight(ell,.5,end,1.e-12)
        tangent = y[4:6]
        # Central finite difference, compared at the same physical time.
        delta = .002
        fd = (flight(ell,.5+delta,end,2.e-13)[0][:2] -
              flight(ell,.5-delta,end,2.e-13)[0][:2])/(2*delta)
        err = float(np.linalg.norm(fd-tangent))
        step = float(np.linalg.norm(y[:2]-coarse[:2]))
        print(f"{ell:<9g} {clock:10.6f}  {gap:.4e}   {max(pF,f1):.4e}    "
              f"{err:.4e}    {step:.4e}")
        assert err<1.e-4 and step<1.e-5
        rows.append(dict(ell=ell, end=end, clock=clock, pure_clock=pure[8],
                         pure_F=pure[9], pure_error=gap, screened_clock=y[8],
                         screened_F=y[9], F_residual=max(pF,f1),
                         energy_residual=max(pE,e1), tangent=np.linalg.norm(tangent),
                         tangent_error=err, step_error=step))
    return rows


def momentum_rule(h,Q,k,n):
    # b(u)=u exp(-u^2/2). The momenta p +/- h Q/2 have dimensionless
    # energies z +/- p Q cos(theta)/2, z=u+h Q^2/8, u=(p^2-k^2)/(2h).
    a,w = leggauss(n)
    e = 11*a
    assert (k*k/(2*h))>11
    p = np.sqrt(k*k+2*h*e)
    z = e[:,None]+h*Q*Q/8
    y = p[:,None]*Q*a[None,:]/2
    integrand = (z*z-y*y)*np.exp(-z*z-y*y)
    return 2*pi/(2*pi)**3 * (11*p*w) @ (integrand@w)


def normalization():
    k = sqrt(2.)
    print("One-spin free Fourier trace. b(u)=u exp(-u^2/2).")
    print("Q    classical       time_error     max_quad       last_ratio")
    rows = []
    for Q in (0.,1.5,3.):
        exact = (4*pi*k/(2*pi)**3)*(sqrt(pi)/2)*exp(-(k*Q)**2/4)
        integ = quad(lambda t: 2*pi*t*t*exp(-t*t)*np.sinc(t*k*Q/pi),
                     -12.,12.,epsabs=1.e-13,epsrel=1.e-13)[0]
        time = (4*pi*k/(2*pi)**4)*integ
        assert abs(exact-time)<5.e-15
        errs, dx = [],[]
        for j in (4,5,6,7,8,9):
            h = 2.**(-j)
            a = momentum_rule(h,Q,k,112)
            b = momentum_rule(h,Q,k,168)
            dx.append(abs(a-b))
            errs.append(abs(b-exact))
            assert dx[-1]<5.e-14
            rows.append(dict(Q=Q,h=h,quantum=b,limit=exact,
                             time_diagnostic=time,time_error=abs(time-exact),
                             error=errs[-1],quadrature_change=dx[-1]))
        ratio = errs[-2]/errs[-1]
        assert abs(ratio-4)<.01
        print(f"{Q:<4} {exact:.9e}  {abs(time-exact):.4e}  "
              f"{max(dx):.4e}     {ratio:.6f}")
    return rows


def write_or_check(name,rows,write):
    table = ROOT/(name+".csv")
    fields = list(rows[0])
    if write:
        with table.open("w",newline="",encoding="utf-8") as fp:
            writer = csv.DictWriter(fp,fieldnames=fields,lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k:f"{v:.14e}" for k,v in row.items()})
        print(f"Wrote {len(rows)} entries of {table.name}.")
        return
    with table.open(encoding="utf-8",newline="") as fp:
        reader = csv.DictReader(fp)
        assert reader.fieldnames==fields
        data = list(reader)
    assert len(data)==len(rows)
    for a,b in zip(data,rows):
        for k in fields:
            atol = 2.e-5 if name=="flights" else 5.e-13
            assert np.isclose(float(a[k]),b[k],rtol=1.e-7,atol=atol),(k,a[k],b[k])
    print(f"Checked {len(rows)} entries of {table.name}.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="regenerate CSVs")
    args = parser.parse_args()
    write_or_check("flights",trajectories(),args.write)
    write_or_check("free_trace",normalization(),args.write)
    print("PASS. Finite diagnostics only.")


if __name__ == "__main__":
    main()
