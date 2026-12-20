"""Coulomb part of the finite exchange coefficient, in the nuclear unit.

R=2|x|, u=r+s-t, v=r+s+t. Integrate in R before the two focal
variables. The two Laguerre columns come from Christoffel-Darboux.
This is floating-point quadrature, not interval certification.
"""
from math import pi, log, ceil, sqrt
import time
import numpy as np
from numba import njit, prange
import mpmath as mp
from scipy.special import roots_legendre


def moments(N, degree):
    # Moments of N^2 sum_{n>N} n^-3 delta_{2(N/n)^2-1}.
    with mp.workdps(45+degree):
        a = mp.mpf(N)
        # Scale first. Unscaled Hurwitz zeta would require an absolute
        # tolerance much smaller than the working precision at large j.
        mu = []
        for j in range(degree):
            s = 3+2*j
            val = mp.mpf(1)/(s-1)-1/(2*a)
            coeff = s/(2*a*a)
            for k in range(1, N):
                term = coeff*mp.bernoulli(2*k)
                if abs(term) < mp.eps*100:
                    break
                val += term
                coeff *= (s+2*k-1)*(s+2*k)/((2*k+1)*(2*k+2)*a*a)
            else:
                raise ArithmeticError("Euler-Maclaurin did not converge to target")
            mu.append(val)
        prev, curr, ans = [], [mp.mpf(1)], []
        for _ in range(degree):
            ans.append(float(mp.fdot(zip(curr, mu))))
            nxt = [mp.mpf(0)]*(len(curr)+1)
            for i, z in enumerate(curr):
                nxt[i] -= 2*z if prev else z
                nxt[i+1] += 4*z if prev else 2*z
            for i, z in enumerate(prev):
                nxt[i] -= z
            prev, curr = curr, nxt
        return np.array(ans)


def shells(N, m):
    n = np.arange(1, N+1)
    if not m:
        return n, n.astype(float)**-3, 0.
    tail = np.unique(np.rint(N/np.cos((2*np.arange(2*m)+1)*pi/(8*m))).astype(np.int64))
    tail = tail[tail>N]
    mat = np.polynomial.chebyshev.chebvander(2*(N/tail)**2-1, m-1).T
    target = moments(N,m)
    w = np.linalg.lstsq(mat, target, rcond=1.e-14)[0]
    if np.linalg.norm(mat @ w-target,ord=np.inf)>5.e-14:
        raise ArithmeticError("tail moment residual")
    if np.sum(np.abs(w)) > 2.:
        raise ArithmeticError("unstable tail compression")
    return np.r_[n, tail], np.r_[n.astype(float)**-3, w/N**2], np.sum(np.abs(w))


@njit(parallel=True)
def columns(R, ns):
    a = np.zeros((len(ns), len(R)))
    b = np.zeros_like(a)
    reciprocal = 1./np.arange(1, int(np.max(ns))+1)
    for row in prange(len(ns)):
        n = ns[row]
        # Split off the rescaled part, where exp(-R/(2n)) may underflow.
        end = np.searchsorted(R, min(1200.*n, 32.*n*n + 200.*n))
        z = R[:end]/n
        c = np.exp(-z/2)
        d = np.zeros(end)
        for j in range(n):
            inv = reciprocal[j]
            for k in range(end):
                d[k] += z[k]*c[k]
                c[k] -= inv*d[k]
        for k in range(end):
            a[row, k] = d[k]
            b[row, k] = c[k]+d[k]/(2*n)
        top = np.searchsorted(R, 32.*n*n + 200.*n)
        if top>end:
            x = R[end:top]/n
            shift = np.floor(x/(1024*log(2.))).astype(np.int64)
            p = np.exp(-x/2+shift*(512*log(2.)))
            h = np.zeros(top-end)
            # Block rescaling. The recurrence matrix at a single step
            # has infinity norm <= 2*x+3 on this part of the grid.
            # A block grows by less than 2^384 when x<=2^22.
            for j0 in range(0,n,16):
                for j in range(j0,min(j0+16,n)):
                    inv=reciprocal[j]
                    for k in range(top-end):
                        h[k] += x[k]*p[k]
                        p[k] -= inv*h[k]
                for k in range(top-end):
                    if abs(p[k])+abs(h[k])>2.**400 and shift[k]>0:
                        p[k] *= 2.**(-512)
                        h[k] *= 2.**(-512)
                        shift[k] -= 1
            for k in range(top-end):
                if shift[k] == 0:
                    a[row,end+k] = h[k]
                    b[row,end+k] = p[k]+h[k]/(2*n)
    return a, b


def panel(h, number, order):
    y, w = roots_legendre(order)
    x = (h*(np.arange(number)[:, None]+(1+y)*0.5)).ravel()
    weights = (x.reshape(-1, order)*w*h).ravel()
    v = np.polynomial.legendre.legvander(y, order)
    m = np.empty((order, order))
    m[:, 0] = (y+1)/2
    m[:, 1:] = (v[:, 2:]-v[:, :-2])/2
    # M[i,j] * w_j integrates cardinal j in the panel parameter up to y_i.
    return x*x, weights, m @ v[:, :-1].T


@njit
def totals(r, w, tri, sq, cuts):
    # sq on the lower triangle (plus diagonal cells that cross it)
    p = len(tri)
    prefix = np.zeros((len(cuts)+1, 2))
    row = np.empty((len(cuts)+1, 2))
    out = np.zeros((len(cuts), 2))
    for i in range(len(r)):
        row[:] = 0.
        v = r[i]
        k = np.searchsorted(cuts, i, side='right')
        stop = min(sq.shape[1], (i//p+1)*p)
        for j in range(stop):
            u = r[j]
            h0 = v-u
            val = w[i]*w[j]*sq[i, j]/2
            if i//p == j//p:
                val *= tri[i%p, j%p]
            a = val*h0*(u*v+h0*h0/6)
            row[k, 0] += a
            row[k, 1] += a*h0/2
            for d in range(k-1, -1, -1):
                if j >= cuts[d]:
                    break
                # Panel boundaries are in x = sqrt(r).
                xleft = 0.5*(sqrt(r[cuts[d]-1])+sqrt(r[cuts[d]]))
                length = xleft*xleft-u
                t = val*length*(u*v+length*(h0/2-length/3))
                row[d, 0] += t
                row[d, 1] += t*h0/2
        prefix[k] += row[k]
        out[:k] += row[:k]
    for d in range(1,len(cuts)):
        prefix[d] += prefix[d-1]
    return out+prefix[:-1]

def evaluate(X, xs, N=None, m=None, order=14, h=2):
    if N is None:
        N = int(2*X)
    if X>8192 or N<X or N<=0 or order<2:
        raise ValueError('outside the supported nuclear grids')
    if m is None:
        m = max(28, int(35+0.18*X**3/N**2))
    cuts = (np.rint(np.asarray(xs)/h).astype(int)*order)
    if min(cuts)<order or xs[-1]>=X or np.max(np.abs(cuts*h/order-np.array(xs)))>1e-10:
        raise ValueError("endpoints must be increasing interior panel boundaries")
    if min(np.diff(cuts), default=1)<=0 or int(X/h)*h!=X:
        raise ValueError("grid")
    r, w, tri = panel(h, int(X/h), order)
    ns, wn, norm = shells(N, m)
    a, b = columns(r, ns)
    c, count = cuts[-1], len(r)
    bc = b[:, :c].copy()
    ac = a[:, :c].copy()
    diag = wn @ (bc**2+ac**2*(1/r[:c]-0.25/(ns[:,None]**2)))
    if not np.isfinite(diag).all() or min(diag)<=0:
        raise ValueError("negative diagonal")
    lda = (0.5*(81/(4*pi**2))**(1/3) * np.cumsum(w[:c]*r[:c]**2*diag**(4/3)))[cuts-1]
    mass = np.cumsum(0.5*w[:c]*r[:c]**2*diag)[cuts-1]
    bc *= wn[:, None]
    ac *= wn[:, None]
    sq = np.empty((count,c))
    for j in range(0, count, 256):
        k = min(j+256, count)
        top = a[:, j:k].T @ bc - b[:, j:k].T @ ac
        bottom = r[j:k, None]-r[None, :c]
        if j<c:
            np.fill_diagonal(bottom[:, j:],1.)
        sq[j:k] = (top/bottom)**2
    ex, mpred = totals(r,w,tri,sq,cuts).T
    radii = 0.5*np.array(xs,dtype=float)**2
    val = ex-lda-(7/(24*pi**2))*np.log(radii)
    miss = mass-mpred
    bound = 2*miss/(X**2-2*radii)
    return np.column_stack((radii, ex, lda, val, miss, bound)), norm


def report(X, xs, **settings):
    start = time.monotonic()
    table, norm = evaluate(X, xs, **settings)
    print("X =", X, settings, "tail variation", norm, "sec", round(time.monotonic()-start, 3))
    print("     radius   exchange         LDA          remainder         mass tail    tail bound")
    for row in table:
        print("%11g %14.8f %14.8f %17.11f %12.3g %12.3g"%tuple(row), flush=True)
    return table


if __name__=='__main__':
    report(96,[2,4,8,16,24,32,48,64])
