"""Exchange of the full negative spectral projector of a neutral TF potential."""
import csv
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from math import pi, sqrt, exp, factorial, log
from functools import lru_cache
import numpy as np
from numba import njit
from scipy.integrate import solve_bvp
from scipy.linalg import solve_banded
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
CX = .75*(3/pi)**(1/3)
ZLIST = [10, 18, 36, 54, 86, 118, 180, 250, 360, 512, 768, 1024, 1536, 2048, 3072, 4096]


def screen():
    # s=log(x), x=Z^(1/3)r, y=log(chi), p=dy/ds, Phi=Z^(4/3) chi/x.
    c = 8*sqrt(2)/(3*pi)
    def ode(s, u):
        y, p = u
        return np.vstack((p, p-p*p+c*np.exp(1.5*s+.5*y)))
    def ends(a, b):
        return np.array([a[0]-a[1]+(2/3)*c*np.exp(-30.), b[1]+3])
    s = np.linspace(-20, 18, 620)
    q = np.exp(s)/(12/c)**(2/3)
    model = solve_bvp(ode, ends, s, np.vstack((-3*np.log1p(q), -3*q/(1+q))),
                      tol=2.e-10, max_nodes=60000)
    assert model.success, model.message
    check = np.linspace(-20., 18., 12001)
    y, p = model.sol(check)
    charge = c*np.trapz(np.exp(1.5*(check+y)), check)
    assert np.max(p) < 0 and abs(charge-1) < 1.e-7
    return model.sol, charge


@njit
def count(d, off, w, b):
    # LDL inertia of H + b W. The eigenvalue sought is E=-b.
    n = 0
    a = 1.
    for i in range(len(d)):
        a = d[i]+b*w[i]-(off*off/a if i else 0.)
        if abs(a) < 1.e-180:
            a = -1.e-180
        if a < 0:
            n += 1
    return n


@njit
def roots(d, off, w):
    n = count(d, off, w, 0.)
    energy = np.empty(n)
    for j in range(n):
        a, b = -65., 20.
        assert count(d, off, w, exp(a)) > j and count(d, off, w, exp(b)) <= j
        for _ in range(54):
            mid = (a+b)*.5
            if count(d, off, w, exp(mid)) > j:
                a = mid
            else:
                b = mid
        energy[j] = -exp(.5*(a+b))
    return energy


def orbitals(z, x, chi, ds):
    # u(x) = sqrt(x)*f(log x). The weight of this eigenproblem is x^2.
    h2 = z**(-2/3)
    w = x*x
    off = -.5*h2/ds**2
    shells, levels = [], []
    err = 0.
    for l in range(1000):
        barrier = .5*h2*(l+.5)**2 - x*chi
        if barrier.min() > 0:
            break
        d = barrier-2*off
        energy = roots(d, off, w)
        if not len(energy):
            break
        g = []
        for j, e in enumerate(energy):
            band = np.array([np.full_like(x, off), d-e*w+1.e-11, np.full_like(x, off)])
            # Inverse iteration in log radius, stay a small distance from the pole.
            # Do not multiply the first random right-hand side by x^2.
            # In the outer tail that would swamp the innermost orbitals.
            rhs = np.random.default_rng(5000*l+j).standard_normal(len(x))
            for _ in range(4):
                f = solve_banded((1, 1), band, rhs, check_finite=False)
                f /= np.linalg.norm(x*f)
                rhs = w*f
            b = (d-e*w)*f
            b[1:] += off*f[:-1]
            b[:-1] += off*f[1:]
            err = max(err, np.max(abs(b))/np.max(abs(f)))
            g.append(x*f)  # g already contains sqrt of radial quadrature weight
            levels.append((l, j+1, e))
        g = np.array(g)
        err = max(err, np.max(np.abs(g@g.T-np.eye(len(g)))))
        shells.append(g)
    assert err < 1.e-7, err
    return shells, levels, err


@lru_cache(None)
def angular(l, m, k):
    # Squared Wigner 3j symbol with three zero magnetic quantum numbers.
    t = (l+m+k)//2
    a,b,c = t-l, t-m, t-k
    f = factorial
    # Keep the multinomial and factorial products as arbitrary-precision
    # integers until the last division. The denominator can exceed 170!.
    multinomial = f(t)//(f(a)*f(b)*f(c))
    return (multinomial**2*f(2*a)*f(2*b)*f(2*c))/f(2*t+1)


@njit
def radial(p, decay):
    carry, ans = 0., 0.
    for a in p:
        ans += a*(a+2*decay*carry)
        carry = a + decay*carry
    return ans


@njit(nogil=True)
def pair_sum(g1, g2, same, inv, coeff, decay):
    ans = 0.
    for i in range(len(g1)):
        for j in range(i+1 if same else len(g2)):
            p = g1[i]*g2[j]*inv
            v = 0.
            for k in range(len(coeff)):
                v += coeff[k]*radial(p, decay[k])
            ans += v*(1 if same and i == j else 2)
    return ans


def contribution(job):
    weight, *args = job
    return weight*pair_sum(*args)


def exchange(shells, x, ds):
    inv = 1/np.sqrt(x)
    jobs = []
    charge = np.zeros_like(x)
    for l, g in enumerate(shells):
        charge += 2*(2*l+1)*(g*g).sum(0)
        for m in range(l+1):
            ks = np.arange(l-m, l+m+1, 2)
            a = np.array([angular(l, m, int(k)) for k in ks])
            assert abs(a@(2*ks+1)-1) < 1.e-10
            jobs.append(((2*l+1)*(2*m+1), g, shells[m], l == m, inv, a, np.exp(-(ks+.5)*ds)))
    if len(jobs) > 12:
        with ThreadPoolExecutor(12) as pool:
            K = sum(pool.map(contribution, jobs))
    else:
        K = sum(map(contribution, jobs))
    vol = 4*pi*x**3*ds
    L = CX*np.sum((charge/vol)**(4/3)*vol)
    rank = sum(2*(2*l+1)*len(g) for l, g in enumerate(shells))
    assert abs(charge.sum()-rank) < 1.e-8
    return rank, K, L


def hydrogen():
    # A doubly occupied analytic 1s orbital, with the same density for L and K.
    ds = .0025
    x = np.exp(np.arange(-16, 6, ds))
    g = 2*x**1.5*np.exp(-x)*np.sqrt(ds)
    _, K, L = exchange([g[None, :]], x, ds)
    exact = CX*(2/pi)**(4/3)*8*pi/(8/3)**3
    assert abs(K-5/8) < 1.e-6 and abs(L-exact) < 1.e-9
    print("Analytic orbital check", K, L, flush=True)


def compute(sol, z, ds, left, right):
    s = np.linspace(left, right, int(round((right-left)/ds))+1)[1:-1]
    x = np.exp(s)
    chi = np.exp(sol(s)[0])
    shells, levels, err = orbitals(z, x, chi, ds)
    rank, K, L = exchange(shells, x, ds)
    K, L = z**(1/3)*K, z**(1/3)*L
    C = 108*pi*pi*(K-L)/(z*log(z))
    return dict(Z=z, ds=ds, left=left, right=right, rank=rank, radial_levels=len(levels),
                X=K, L=L, difference=K-L, coefficient=C, residual=err,
                top_level=max(e for l, j, e in levels)), levels


def run(extend=False):
    sol, charge = screen()
    hydrogen()
    print("Integrated TF charge", charge, flush=True)
    prefix = "large_" if extend else ""
    charges = [6144, 8192, 12288, 16384, 24576, 32768] if extend else ZLIST
    grids = [(.005, -18, 10), (.0025, -18, 10), (.00125, -18, 10), (.00125, -20, 12)]
    if not extend:
        grids = [(.02, -16, 8), (.01, -16, 8), (.005, -16, 8)] + grids
    with (HERE/(prefix+"meshes.csv")).open("w", newline="") as fp, \
         (HERE/(prefix+"levels.csv")).open("w", newline="") as out:
        w = csv.writer(out)
        w.writerow(["Z", "l", "radial_index", "scaled_energy"])
        for z in charges:
            results = []
            for ds, left, right in grids:
                r, levels = compute(sol, z, ds, left, right)
                if not results and z == charges[0]:
                    mw = csv.DictWriter(fp, fieldnames=r.keys())
                    mw.writeheader()
                mw.writerow(r)
                results.append((r["rank"], round(r["coefficient"], 6)))
            w.writerows((z, *level) for level in levels)
            print(z, results, flush=True)
            fp.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extend", action="store_true", help="Run the higher charges in separate tables")
    args = parser.parse_args()
    with threadpool_limits(1):
        run(args.extend)
