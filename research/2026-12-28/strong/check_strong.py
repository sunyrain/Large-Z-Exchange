"""Independent finite checks for Strong-One-Body-Exchange.

Python 3.10+, NumPy. The grid is a finite matrix test of spectral and
trace identities. It is not a discretization of a physical atom and
does not constitute numerical evidence for a continuum limit.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


def require(ok, why):
    if not ok:
        raise ValueError(why)


def powers():
    # Powers of s at the high positive end.  C_j is the jth cutoff commutator.
    b, p = Q(3, 4), Q(1, 2)
    cutoff = b+3*(p-1)
    c1field = b+p-2
    c2field = b+2*p-3
    direct_rough = b-1
    improved_rough = -1
    require(max(cutoff, c1field, c2field, improved_rough) == -Q(3, 4),
            "high band power")
    require(direct_rough+Q(1, 4) == 0 and cutoff+b == 0,
            "both possible nonsummable exponents")
    require(cutoff+Q(1, 4) == -Q(1, 2), "weighted summability")
    # Initial and outer powers.
    require(Q(3, 2)+Q(3, 4)-4 <= -Q(3, 4), "wide initial linear cost")
    require(Q(1, 2)+Q(1, 4)-4 <= -Q(1, 2), "wide initial weighted cost")
    h, d = Q(1, 3), Q(5, 27)
    require(Q(5, 4)*(h-d) == d, "maximal field scale")
    require(2*(4*d-1)+3*(h-d) == -Q(2, 27), "edge shift")
    require(-3+2*Q(5, 4) == -Q(1, 2), "outer field")
    require(-Q(1, 6)+Q(1, 18) == -Q(1, 9), "inner ball splitting")
    require(Q(1, 4)*Q(1, 2) > Q(1, 10), "log absorption")
    print("exact high exponents: -3/4 and -1/2; "
          "two bounds without the density improvement reach 0.")
    print("exact outer exponents: -1/2 in radius ratio, -2/27 for the shift.")


def relerr(a, b):
    return np.linalg.norm(a-b)/max(1., np.linalg.norm(b))


def grid(n):
    """One real scalar block represents two identical spin blocks."""
    ell = .95/n
    xyz = np.indices((n, n, n)).reshape(3, -1).T/n - (n-1)/(2*n)
    x, y, z = xyz.T
    angle = 2*np.pi
    r = np.linalg.norm(xyz, axis=1)
    eye = np.eye(n)
    line = 2*eye-np.roll(eye, 1, axis=0)-np.roll(eye, -1, axis=0)
    lap = (np.kron(line, np.kron(eye, eye))
           + np.kron(eye, np.kron(line, eye))
           + np.kron(eye, np.kron(eye, line)))
    potential = (-1.72-.24*np.cos(angle*x)-.13*np.sin(angle*(y+z))
                 +.08*np.cos(angle*(2*x-y))+.043*np.sin(angle*z))
    k = (.5*(n*ell)**2)*lap+np.diag(potential)
    e, u = np.linalg.eigh(k)
    ref = (e < 0).astype(float)
    rank = int(ref.sum())
    require(0 < rank < n**3, "reference requires both spectral signs")
    p = (u*ref) @ u.T

    # Put the top spin pair of the reference at a half-filled true level.
    smooth = -.09*ell*(2+np.sin(angle*(x-z)+.19))
    rough = .01*ell**2*np.sign(y-.47*x+.17*z+.001)
    ep, v = np.linalg.eigh(k+np.diag(smooth+rough))
    j = rank-1
    shift = -ep[j]
    ep += shift
    smooth += shift
    full = smooth+rough
    occ = np.zeros_like(ep)
    occ[:j] = 1.
    occ[j] = .5
    require(shift > 0 and ep[j] == 0, "finite Fermi shift")
    require(min(ep[j]-ep[j-1], ep[j+1]-ep[j]) > 1e-10, "isolated level")
    g = (v*occ) @ v.T
    f = g-p
    charge = int(round(2*np.trace(g)))
    require(charge == 2*rank-1, "fixed integer spin-summed charge")

    mask = (r <= .33).astype(float)
    chi = .5+.5*np.cos(np.pi*np.clip((r-.33)/.16, 0., 1.))
    c0 = np.diag(chi)
    c1 = k @ c0-c0 @ k
    c2 = k @ c1-c1 @ k
    c3 = k @ c2-c2 @ k
    xw0 = np.diag(chi*smooth)
    delta = e[:, None]-ep[None, :]

    def mixed(a):
        return u.T @ a @ v

    # Expansion by three smooth cutoff commutators and one smooth-field
    # commutator. No derivative is taken of the discontinuous remainder.
    numerator3 = mixed(c3-c2*full)
    numerator2 = mixed(-c1*full-(k @ xw0-xw0 @ k-xw0*full))
    numerator1 = mixed(-c0*rough)
    lhs = mixed(c0)
    errors = []
    separated = []
    zero_hits = 0
    for side in (1, -1):
        weight = np.sqrt(occ if side == 1 else 1-occ)
        active = (side*e[:, None] > ell) & (weight[None, :] > 0)
        require(active.any(), "both signs must be tested")
        zero_hits += int(np.count_nonzero(active[:, j]))
        denom = delta[active]
        require(np.min(side*denom) >= ell-1e-12, "ordered gap")
        rhs = (numerator3[active]/denom**3 + numerator2[active]/denom**2
               + numerator1[active]/denom)
        wt = np.broadcast_to(weight, active.shape)[active]
        errors.append(relerr(rhs*wt, lhs[active]*wt))
        separated.append(int(np.count_nonzero(active)))
    require(max(errors) < 2e-10, "separated spectral equation")
    require(zero_hits > 0, "zero level not exercised")

    # Subtract the two opposite fillings, including the complementary
    # occupations on the side of a negative reference row.
    ug = u.T @ (chi[:, None]*g)
    up = u.T @ (chi[:, None]*p)
    uc = u.T*chi
    low, pos, neg = abs(e) <= ell, e > ell, e < -ell
    low_block = low[:, None]*(u.T @ (chi[:, None]*f))
    pos_block = pos[:, None]*(ug-up)
    neg_block = neg[:, None]*((uc-up)-(uc-ug))
    reconstructed = u @ (low_block+pos_block+neg_block)
    err_blocks = relerr(reconstructed, chi[:, None]*f)
    require(err_blocks < 2e-11, "opposite-filling subtraction")

    # Finite symmetric kernel with a bounded diagonal. Compare the signed
    # trace to a direct absolute sum. The two spin blocks are identical.
    offsets = xyz[:, None, :]-xyz[None, :, :]
    kernel = 1/np.sqrt(np.sum(offsets**2, axis=-1)+(.55/n)**2)
    q, dens = 2*np.diag(p), 2*np.diag(g)
    cx = .75*(3/np.pi)**(1/3)
    derivative = (4/3)*cx*q**(1/3)
    j_kernel = (mask[:, None]*p)*mask[None, :]
    t = ell*(j_kernel*kernel-np.diag(mask*derivative))
    dg = (kernel*g*g).sum(axis=1)-cx*dens**(4/3)
    dp = (kernel*p*p).sum(axis=1)-cx*q**(4/3)
    rem = cx*(dens**(4/3)-q**(4/3))-derivative*(dens-q)
    test = mask*np.sign(dg-dp+rem)
    value = np.sum(mask*abs(dg-dp+rem))
    quadratic = np.dot(test, (kernel*f*f).sum(axis=1))
    cross = 2*np.dot(test, (kernel*(p-j_kernel)*f).sum(axis=1))
    linear = (2/ell)*np.dot(test, np.diag(t @ reconstructed))
    err_trace = abs(value-(quadratic+cross+linear))/max(1., value)
    require(err_trace < 2e-10, "absolute integral identity")
    return dict(side=n, dimension=n**3, charge=charge, shift=shift,
                plus_pairs=separated[0], minus_pairs=separated[1],
                zero_pairs=zero_hits, spectral_error=max(errors),
                subtraction_error=err_blocks, sign_error=err_trace,
                absolute_sum=value, quadratic=quadratic, mixed=cross,
                linear=linear)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("strong.csv"))
    args = parser.parse_args()
    powers()
    data = [grid(n) for n in (5, 7, 9)]
    with args.output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: (format(v, ".11g") if isinstance(v, float) else v)
                          for k, v in row.items()} for row in data)
    for row in data:
        print("n={side} charge={charge} opposite={plus_pairs}+{minus_pairs} "
              "zero={zero_pairs} absolute={absolute_sum:.8f}".format(**row))
    print("All finite spectral and sign identities within 2e-10.")
    print("The finite matrices are algebra tests. No atomic extrapolation.")


if __name__ == "__main__":
    main()
