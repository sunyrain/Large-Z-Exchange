"""Checks for Ball-Averages-and-Pairs.

No atomic systems are simulated. The wave test integrates slices of a sphere
and a ball and differentiates the sphere integral. Requires Python and NumPy.
"""
from fractions import Fraction as F
from math import factorial
from os import environ
for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    environ[var] = '1'
import numpy as np
if not __debug__:
    raise RuntimeError('Run without -O')


def exact(order=48):
    # Even Taylor coefficients in (4), with no floating arithmetic.
    S = [F((-1)**j, factorial(2*j+1)) for j in range(order+1)]
    C = [(2*j+1)*S[j] for j in range(order+1)]
    M = [3*S[j]/(2*j+3) for j in range(order+1)]
    for j in range(order+1):
        assert C[j] == F((-1)**j, factorial(2*j))
        assert S[j] == M[j]*(1+F(2*j,3))
        prod = sum(M[j-1-i]*C[i] for i in range(j))
        res = 4**j*S[j]
        if j:
            res += F(4**j,3)*M[j-1]-F(2,3)*prod
        assert res == (1 if j==0 else 0)
    print("Taylor identity and two derivatives:",order+1,
          "coefficients through degree",2*order)
    for p in [F(2,5),F(2,3)]:
        e = F(-1,3)
        a = -3*p/2
        assert e+p/2 <= 0 and 3*e/5+p/5 <= 0 and 2*e/3+p/6 <= 0
        assert a+5*p/2 == p and a+3*p/2 == 0
        assert -p/2-a == p
        assert 3*p/2-p/2 == p
        assert F(1,1500)<p/2
        for defect in [F(0),F(1,4),F(1,2)]:
            alpha = 1-defect
            assert (p/2-p)*2*alpha+p == p*defect
            assert 2*(p-p/2)*defect == p*defect
    assert F(2,3)*F(7,24) == F(7,36)
    print("Spectral scales: two endpoint powers and three Holder exponents")


def nodes(n):
    x,w = np.polynomial.legendre.leggauss(n)
    return (1+x)*.5,w*.5


def sweep(n):
    # Units R=1. Smooth probability density on the interval (1,2).
    v,dv = nodes(n)
    u = v+1
    h = v*(1-v)
    c = .125
    mass = dv*np.exp(-c/h)
    mass /= mass.sum()
    part = mass*(2-u*c*(3-2*u)/h**2)/3
    t,dt = nodes(n//2)
    def data(z):
        arg = np.outer(z,t)
        wave = np.cos(arg)
        sphere = wave@dt
        ball = wave@(1.5*(1-t*t)*dt)
        cosine = sphere-(arg*np.sin(arg))@dt
        return sphere,ball,cosine

    errors = []
    for sr in [F(1),F(99,100),F(1,2),F(1,3),F(1,128),F(1,10000)]:
        scales = [sr]
        while 2*scales[-1] <= 1:
            scales.append(2*scales[-1])
        assert F(1,2) < scales[-1] <= 1
        for f in [0,1e-4,.5,1,3,8,16,32,60]:
            small = tail = grad = support = 0.
            prefix = 1.
            defect = partial = 0.
            for b in scales:
                assert support+2*b<=7 and 4*b <= 8
                z = f*float(b)*u
                sph,ball,cos = data(z)
                twice,dbl,_ = data(2*z)
                P = z*z*(4*dbl-2*ball*cos)/3
                defect = max(defect,abs(twice+P-1).max())
                partial = max(partial,abs(mass@twice-part@dbl))
                small += prefix*(mass@P)
                grad += (float(b)*f*f*prefix)**2
                tail = prefix*(part@dbl)
                prefix *= mass@twice
                support += 4*b
            norm = f*f+float(sr)**2*f**4
            errors.append((defect,partial,abs(small+tail-1),
                           0. if f==0 else grad/norm))
    print("Gauss orders",n,n//2,"profiles",len(errors))
    for label,v in zip(["pointwise","parts","reconstruction",
                        "derivative ratio squared"],np.max(errors,axis=0)):
        print("  %-24s %.6g"%(label,v))
    return np.array(errors)


if __name__ == '__main__':
    exact()
    for n in (240,320):
        values = sweep(n)
        assert values[:,:3].max() < 2e-8
        assert values[:,3].max() < 8
    print("PASS. The finite checks do not certify the atomic estimates.")
