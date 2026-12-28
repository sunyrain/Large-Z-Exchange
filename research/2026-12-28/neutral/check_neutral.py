"""Neutral exchange threshold. Reproduction diagnostics, not interval proofs.
Python 3, NumPy and SciPy. All lengths in the count use u=log(r/a).
"""
from fractions import Fraction as F
from math import pi, log, sqrt
import numpy as np
from scipy.integrate import solve_bvp, simpson, solve_ivp

# Charge-one Thomas-Fermi solution in logarithmic variables (m, log y).
a = 0.5*(3*pi/4)**(2/3)
A, B = -32., 22.
x = np.linspace(A, B, 430)


def system(t, V):
    m, z = V
    return np.array([m+m*m-np.exp(z), .5*(3.-m)])


def boundary(left, right):
    # Left Coulomb value and right linear stable direction of the fixed point.
    return np.array([left[1]-1.5*A,
                     (7+sqrt(73))*.5*(right[0]-3)-12*(right[1]-log(12))])


v = np.logaddexp(0., x-log(144)/3)
guess = np.array([3*(-np.expm1(-v)), 1.5*(x-v)])
sol = solve_bvp(system, boundary, x, guess, tol=2.e-11, max_nodes=60000)
assert sol.success
assert np.max(sol.rms_residuals) < 2.1e-11


def profile(t):
    m, z = sol.sol(t)
    chi = np.exp(2*z-3*t)
    return a*np.exp(t), 2*a*np.exp(t)*chi


XX = (9, 18, 36, 72, 144)


def count(d, cap):
    """Sturm pivots for the Numerov formula at prescribed angular thresholds."""
    w = np.linspace(A, B, int((B-A)*d)+1)
    r, f = profile(w)
    assert np.max(f) < 1
    result = {}
    for X in XX:
        mu = np.arange(X)+.5
        Z = X**3
        S = (Z*(1+log(Z)))**.8/X**4
        marks = np.array([0, S/8, S])
        g = f[None, :]-2*marks[:, None]*r[None, :]**2
        weyl = Z*(4/(3*pi))*simpson(np.maximum(g, 0)**1.5, x=w, axis=1)
        assert abs(weyl[0]/Z-1) < 1.e-10
        # Truncate only the far forbidden region. Vary the cap with the mesh.
        g = np.maximum(g, -cap)
        z = np.full((len(marks), X), np.inf)
        n = np.zeros_like(z, dtype=np.int64)
        c = (mu[None, :]/d)**2
        assert 12 > (cap+1)*(X/d)**2
        for row in ((X/d)**2*g[:, 1:-1]).T:
            b = row[:, None]-c
            z = 2-b/(1.+b/12)-1./z
            n += z < 0
        assert np.all(np.isfinite(z))
        assert np.all(np.diff(n, axis=1) <= 0)
        assert np.all(np.diff(n, axis=0) <= 0)
        cnt = n @ (4*mu).astype('int64')
        # Re-sum with degeneracy 2 j^2 up to the last included angular momentum.
        for val, row in zip(cnt, n):
            assert val == sum(2*int(np.count_nonzero(row > k))**2
                              for k in range(row.max()))
        result[X] = n, cnt, weyl
    return result

def direct(X, ell, tol):
    """Independent two-sided phase calculation for the near-integer example."""
    mu = ell + .5
    omega = X/2

    def inward(t):
        side = 1 if t < 0 else -1

        def eq(y, v):
            ang = v[0]
            rr, gg = profile(y)
            return (side*(omega*np.cos(ang)**2 +
                          (X*X*gg-mu**2)/omega*np.sin(ang)**2),)

        soln = solve_ivp(eq, (t, 0), [np.arctan(omega/mu)], first_step=.01,
                         max_step=.04, rtol=tol, atol=tol*1.e-2, method="DOP853")
        assert soln.success
        return soln.y[0, -1]

    return (inward(A)+inward(B))/pi


if __name__ == "__main__":
    coarse = count(256, 8)
    medium = count(512, 12)
    fine = count(1024, 20)
    print("Neutral Thomas-Fermi counts, two spins. Phase mass normalized to 1.")
    print("X       Z      T=0     T*=1/8      T*=1    Weyl(1/8)    Weyl(1)")
    differences = []
    for X in XX:
        n, cnt, weyl = fine[X]
        assert np.array_equal(n, medium[X][0])
        print("%3d %7d %8d %10d %10d %12.1f %12.1f" %
              (X, X**3, *cnt, *weyl[1:]))
        for t, ell in np.argwhere(n != coarse[X][0]):
            differences.append((X, int(t), int(ell), int(coarse[X][0][t, ell]), int(n[t, ell])))
    print("512 and 1024 agree in all %d radial counts." % (3*sum(XX)))
    print("Changed at 256 (X, column, ell, coarse, fine):", differences)
    assert differences == [(144, 0, 10, 223, 222)]
    for tol in (1.e-11, 4.e-13):
        phase = direct(144, 10, tol)
        print("Two-sided phase / pi, X=144, ell=10, tol %.0e: %.6f" % (tol, phase))
        assert 222.99576 < phase < 222.99578

    # The four bookkeeping steps here use exact rational arithmetic.
    split, top, s, target = F(1, 5), F(2, 5), F(-8, 5), F(5, 3)
    powers = (2-2*split, 2-top, 1+top, 3+s+split)
    assert all(p < target for p in powers)
    assert target/3 < F(3, 5)
    assert F(7, 5)+F(3, 5) == 2
    assert F(1, 6)+F(7, 10) < 1
    assert 1+2*F(4, 9)/3 == F(35, 27)
    assert 1+2*F(3, 5)/3 == F(7, 5)
    print("Radial end, top, phase, shift powers in X:", *powers, "<", target)
    for j in range(4, 120, 2):
        assert F(j, 2)/(8*F(j, 2)) == F(1, 8)
    # At M=W^p check the endpoint powers. Each difference is affine in p.
    for p in (F(3, 5), F(1)):
        D = 2-p
        b = -D/7
        shell = F(3, 2)*p - 1
        assert shell-b >= F(1, 10)
        assert -3*b <= p and -7*b == D
        assert p-2*(p-1) == D
        assert F(3, 2)*p - shell == 1
        assert (4*p-2*shell-(p-1))/3 == 1
    print("Kinetic, particle, paired Coulomb and spherical powers: PASS")
