"""Finite checks for Interface-Obstruction.tex.

No finite calculation establishes the semiclassical kernel approximation
or the Sobolev tail estimates for the correcting density.
"""
from fractions import Fraction as Q

import mpmath as mp
import sympy as sp


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def logarithm(x, m=64):
    """Outward rational bounds by the atanh series for x > 1."""
    t = (x-1)/(x+1)
    lo = 2*sum(t**(2*j+1)/(2*j+1) for j in range(m))
    hi = lo+2*t**(2*m+1)/((2*m+1)*(1-t*t))
    return lo, hi


def coefficient():
    lo, hi = Q(0), Q(0)
    for j, sign in [(1, 1), (5, 1), (3, -1), (7, -1)]:
        ratio = Q(j, 4)
        weight = sign*(1-ratio**2)/(2*ratio)
        left, right = logarithm((1+ratio)/abs(1-ratio))
        lo += min(left*weight, right*weight)
        hi += max(left*weight, right*weight)
    check(Q(2, 5) < lo < hi < 1 and hi-lo < Q(1, 10**10), "sign")
    return float(lo), float(hi)


def simp(matrix):
    return matrix.applyfunc(sp.expand_complex)


def proj(v):
    return simp(simp(v*v.H)/sp.expand_complex((v.H*v)[0]))


def matrix_test():
    # Exact complex arithmetic. The reverse projection formula is tested
    # with nonzero leakage into both orthogonal complements.
    eye = sp.eye(4)
    phase = (3+4*sp.I)/5
    zeta = sp.diag(sp.I, -1, -sp.I, 1)
    trials = 0
    for index in (1, 3, 5, 7):
        pplus = sp.zeros(4)
        pminus = sp.zeros(4)
        pzero = sp.zeros(4)
        for spin, phase_i in [(1, sp.Integer(1)), (-1, phase)]:
            u = sp.Matrix([1, phase_i, 1, phase_i])/2
            v = zeta*u
            check(simp(u.H*v)[0] == 0, "copy phase")
            v1 = u + v/index + sp.Matrix([1, 0, 1, 0])/7
            w = sp.Matrix([1, 0, 0, 1])
            q = simp(proj(v1) + proj((eye-proj(v1))*w))
            a = simp(q*v)
            pv = proj(v)
            inv = q + simp(a*a.H)/sp.expand_complex(1-(a.H*a)[0])
            pp = simp((eye-pv)*inv*(eye-pv))
            check(pp == simp(pp*pp) and pp.trace() == 2, "Gram inverse")
            z = simp(pp*u)
            base = simp(pp-proj(z)+proj(u))
            check(base == simp(base*base) and base.trace() == 2, "replace")
            check(simp(base*v) == sp.zeros(4, 1) and simp(base*u) == u,
                  "row membership")
            pzero += base
            for sign, target in [(1, pplus), (-1, pminus)]:
                rotated = (12*u + sign*spin*5*v)/13
                changed = simp(base-proj(u)+proj(rotated))
                check(changed == simp(changed*changed), "rotated projection")
                for j in range(4):
                    target[j, j] += changed[j, j]
                trials += 1
        for j in range(4):
            check(sp.simplify(pplus[j, j]-pzero[j, j]) == 0 and
                  sp.simplify(pminus[j, j]-pzero[j, j]) == 0, "spin density")
    return trials


def half_overlap():
    # A polynomial envelope on the negative half interval checks only the
    # endpoint calculation. The proof uses a smooth compactly supported bump.
    mp.mp.dps = 40
    errors = []
    for m in (4, 12, 36, 108):
        omega = (2*m+1)*mp.pi/4
        check(abs(mp.exp(4*mp.j*omega)+1) < mp.mpf("1e-35"), "total overlap")
        signal = mp.quad(lambda t: -(1-t*t)**8 * mp.sin(omega*t),
                         [-1, mp.mpf("-.5"), 0])
        errors.append(float(abs(omega*signal-1)))
    check(errors[-1] < 0.003 and errors[-1] < errors[0]/100, "half overlap")
    return errors


def powers():
    amp, cutoff, angular, theta = -Q(1, 128), -Q(3, 128), Q(1, 16), Q(9, 16)
    count = 2*(angular-1)
    cost = count+2*theta
    leading = 1+count+theta-amp
    check(cost == -Q(3, 4) and leading == -Q(39, 128), "scales")
    normalized = {
        "mean projection": 2*theta+amp,
        "near freeze": 1+4*cutoff+amp,
        "Schur": 2*amp-cutoff,
        "tail HS": 2*amp-count/2,
        "flat layer": 1+2*cutoff+amp,
        "angular": angular+cutoff+amp,
        "symbol": amp-cutoff,
    }
    check(min(normalized.values()) > 0, normalized)
    return min(normalized.values())


def main():
    print("Certified sign enclosure, endpoints shown as floats", coefficient())
    print("Exact rotated projections", matrix_test())
    print("Half-overlap relative errors", half_overlap())
    print("Smallest relative power", powers())
    print("PASS")


if __name__ == "__main__":
    main()
