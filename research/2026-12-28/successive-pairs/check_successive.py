"""Audit the finite steps of Successive-Pair-Transfer, using NumPy.

No atom is simulated. The continuum hypotheses and the passage to infinite
dimension require mathematical review. Run with python -I -B and no -O.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import numpy as np
if not __debug__:
    raise RuntimeError("assertions must be enabled")


def exact():
    # Coordinates are T_F^2, q(X), q(F), m_F b_F.
    def add(*args):
        return tuple(sum(col) for col in zip(*args))
    def twice(arg):
        return tuple(2*a for a in arg)
    def residual(var):
        return (0, 6 if var == 'X' else 0, 6 if var == 'F' else 0, 9)
    pf = add((2, 0, 0, 0), twice(residual('F')))
    px = add(pf, (0, 6, 4, Q(1, 2)))
    tx = add(twice(px), twice(residual('X')))
    assert tx == (4, 24, 32, 55)
    print("Lemma 1 coefficients", *map(int, tx))
    # Integrate t^-5 times the permitted volume of centres, divided by pi.
    near = Q(1, 3)*(Q(1, 2)**4-Q(1, 3)**4)
    remote = Q(4, 3)*sum(Q(comb(3, i), 4-i) for i in range(4))
    assert near == Q(65, 3888) and remote == 5 and remote < 300*near
    print("Ball measures times R, containing family and touching tail", near, remote)
    assert -Q(1, 18)+Q(5, 6*3000)+Q(9, 6000)<-Q(1, 20)
    # Second argument, coordinates T_F^2,q(X),q(F),D_*^2,b_B^2.
    pf = (2,0,24,18,0)
    px = add(pf,(0,6,4,0,Q(1,2)))
    tx = twice(add(px,(0,12,0,9,0)))
    assert tx == (4,36,56,54,1)
    print("Lemma 5 coefficients", *map(int,tx))
    # All inequalities are affine in sigma and r=log_Z R over a trapezoid.
    for sigma in [Q(0), Q(1,18)]:
        e = -Q(1,3)-sigma
        p = -2*e/3
        assert p == Q(2,9)+2*sigma/3 <= Q(7,27)
        for r in [Q(0),p]:
            h = -r/2
            a = e/2-5*r/4
            tau = e/2+r/4
            alpha = a+r
            lam = tau-h
            assert a >= 4*e/3 > -Q(2,3)
            assert 3*e/5-a/5 == tau
            assert 2*e/3-a/6 == tau+(a+r)/6
            assert a+5*r/2 == e-a and a+3*r/2 == tau
            assert 2*tau+r == e+3*r/2 == 2*lam
            assert -Q(2,3)+r < alpha == 2*h+lam <= 0
            assert e+r == h+2*lam
            assert lam/2 == -3*(p-r)/8 <= 0
            assert max(-Q(1,12)+r/8,-Q(1,6)+r/2,-Q(2,3)+3*r/2) <= -Q(1,27)
        assert e/2+Q(3,4)*Q(2,9)==-sigma/2
    assert Q(7,24)*Q(2,9) == Q(7,108)
    print("Four spectral scale corners, ordered energy loss and the coefficient 7/108")
    for n in (2, 3, 17, 128, 4096):
        for p in [Q(1,3), Q(1,n+1), Q(1,n**2)]:
            high = [1-p]*n
            low = [p]*n
            m = len(high)+sum(low)
            b = sum(1-x for x in high)+sum(low)
            qx = sum(x*(1-x) for x in high)
            qf = qx+sum(x*(1-x) for x in low)
            var = (1-p)*n*n-((1-p)*n)**2
            assert (var/qx, qf/qx) == (n, 2)
            assert var/(m*b) == (1-p)/(2*(1+p))
    print("Whole-group mixtures: 15 exact examples through group size 4096")


def dagger(a):
    return a.conj().T


def sq(a):
    return float(np.vdot(a, a).real)


def real(a):
    return float(a.real)


def states(rng, d, k, frozen, vacant, count):
    # Rotate random fixed-number states to a position basis using all
    # minors, independently of the annihilation code below.
    def rand(*shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    positions = list(combinations(range(d), k))
    active = [tuple(range(frozen))+s for s in
              combinations(range(frozen, d-vacant), k-frozen)]
    u, _ = np.linalg.qr(rand(d,d))
    data = u[np.array(positions)[:,None,:,None],np.array(active)[None,:,None,:]]
    rot = np.linalg.det(data)
    psi = rand(len(active), count)
    psi /= np.linalg.norm(psi)
    psi = rot@psi
    mask = np.array([[float(i in occ) for i in range(d)] for occ in positions])
    prob = np.sum(abs(psi)**2, axis=1)
    density = mask.T@prob
    ordered = (mask.T*prob)@mask - np.diag(density)
    # Signed action of a_i in the exterior basis.
    lower = {s:l for l,s in enumerate(combinations(range(d), k-1))}
    ann = np.zeros((d,len(lower),len(positions)))
    for l,s in enumerate(positions):
        for j,i in enumerate(s):
            ann[i, lower[s[:j]+s[j+1:]], l] = (-1)**j
    removed = (ann@psi).reshape(d,-1)
    g = removed@dagger(removed)
    # dGamma acts on the same state for full and compressed observables.
    def op(M):
        terms = (M@removed).reshape(d,len(lower),count)
        return np.einsum('ijl,ijc->lc',ann,terms)
    # Apply a_i^* a_j^* to the state directly in two successive
    # exterior sectors. Position and purification indices stay separate.
    def raise_sector(z, number):
        high = {s:i for i,s in enumerate(combinations(range(d), number+1))}
        shape = (len(high),d)+z.shape[1:]
        ret = np.zeros(shape, dtype=complex)
        for col,s in enumerate(combinations(range(d),number)):
            for i in range(d):
                if i in s:
                    continue
                r = sum(j<i for j in s)
                ret[high[s[:r]+(i,)+s[r:]], i] = (-1)**r*z[col]
        return ret
    pair = raise_sector(raise_sector(psi,k),k+1)
    z = pair.transpose(1,2,0,3).reshape(d*d,-1)
    gram = (z@dagger(z)).reshape(d,d,d,d)
    def holes(P,Q):
        # Sum of squares with creation columns of Gram matrices P,Q.
        return real(np.einsum("ijkl,ik,jl",gram,P,Q))
    return psi,g,op,density,ordered,holes


def audit():
    rng = np.random.default_rng(20261228)
    rng_bands = np.random.default_rng(2026122808)
    discrepancies = []
    band_pairs = 0
    ordered_costs = []
    active_pairs = 0
    mixed_cases = 0
    ratios = []
    small = []
    def check(a,b):
        val = float(np.max(np.abs(a-b)))
        discrepancies.append(val)
        assert val < 4.e-10,(val,a,b)
    def le(a,b):
        assert a <= b+4.e-10,(a,b)
    total = 0
    for d,k,frozen,vacant in [(5,2,0,0),(6,3,0,0),(7,3,1,1),(8,4,1,1),
                               (9,4,2,1),(9,5,1,2),(7,4,4,3)]:
        for count in [1,4]:
            for _ in range(4):
                psi,g,op,n,p,holes = states(rng,d,k,frozen,vacant,count)
                total += 1
                check(sq(psi),1.)
                check(np.diag(g),n)
                check(p.sum(axis=1),(k-1)*n)
                Dmat = np.outer(n,n)-abs(g)**2-p
                ev,S = np.linalg.eigh(g)
                def proj(which):
                    return S[:,which]@dagger(S[:,which])
                I = np.eye(d)
                for trial in range(8):
                    b = (rng.random(d) < .25+.1*trial).astype(float)
                    b[trial%d] = 1
                    w = rng.random(d) if trial%2 else (rng.random(d)>.5).astype(float)
                    x = w*b
                    F,X = np.diag(b),np.diag(x)
                    # Include a single unbounded label and partitions in
                    # independent complex bases unrelated to occupation.
                    U,_ = np.linalg.qr(rng_bands.normal(size=(d,d))+
                                       1j*rng_bands.normal(size=(d,d)))
                    bands = [V@dagger(V) for V in
                             np.array_split(U,1 if trial==0 else 3,axis=1)]
                    check(sum(bands),I)
                    db,dx = b@Dmat@b,x@Dmat@b
                    for choose in (np.ones(d,dtype=bool),(ev>1.e-9)&(ev<1-1.e-9)):
                        A,H = proj(choose),proj(choose&(ev>=.5))
                        J = A-H
                        eta = A@g@A
                        beta = H@(I-eta)+J@eta
                        mu = H+J@eta
                        m,bad = [max(real(np.trace(F@y)),0.) for y in (mu,beta)]
                        def T(y):
                            return op(A@y@A)-np.trace(eta@y)*psi
                        def q(y,z):
                            return real(np.trace((A-eta)@y@eta@z))
                        def C(y):
                            return J@y@H
                        def W(y):
                            return op(C(y)-dagger(C(y)))
                        tx,tf = T(X),T(F)
                        check(q(F,F)-sq(tf),db)
                        check(q(F,X)-real(np.vdot(tf,tx)),dx)
                        check(np.vdot(tx,W(F)).real,
                              (np.vdot(op(C(X)),op(C(F)))-
                               np.vdot(op(dagger(C(X))),op(dagger(C(F))))).real)
                        le(sq(op(dagger(C(X)))),m*bad)
                        le(sq(tx-W(X)-(op(J@X@J)-np.trace(eta@J@X)*psi)),9*m*bad)
                        le(q(X,X)-real(np.vdot(tx,W(X))),2*bad)
                        cost = 4*sq(tf)+24*q(X,X)+32*q(F,F)+55*m*bad
                        le(sq(tx),cost)
                        if cost>1.e-8:
                            ratios.append(sq(tx)/cost)
                        # Lemma 5, normal ordering and every ordered block.
                        N = np.trace(H@X)*psi-op(H@X@H)
                        qhole = real(np.trace((H-H@eta)@(H@X@H@X@H)))
                        le(qhole,2*q(X,X))
                        two = holes(H@X@H,H@X@H)
                        if two>1.e-9:
                            active_pairs += 1
                        check(sq(N),qhole+two)
                        B = [max(0.,real(np.trace(F@U@beta@U))) for U in bands]
                        Dir = [max(0.,real(np.trace(F@U))) for U in bands]
                        U = bands[-1]
                        Dir[-1] = max(0.,real(np.trace(F@U@H@U)))
                        Ms = [H@U@X@U@H for U in bands]
                        dstar = 0.
                        csum = np.zeros_like(psi)
                        for i,U in enumerate(bands):
                            for j,V in enumerate(bands):
                                band_pairs += 1
                                cap = Dir[min(i,j)]*B[max(i,j)]
                                term = op(H@U@X@V@J)
                                le(sq(term),cap)
                                if i>j and sq(term)>1.e-10:
                                    mixed_cases += 1
                                csum += term
                                le(holes(Ms[i],Ms[j]),cap)
                                dstar += cap**.5
                        check(csum,op(dagger(C(X))))
                        le(two,dstar**2)
                        le(sq(csum),dstar**2)
                        particle = op(J@X@J)-np.trace(eta@J@X)*psi
                        le(sq(tx-particle),12*q(X,X)+9*dstar**2)
                        ordered = 4*sq(tf)+36*q(X,X)+56*q(F,F)+54*dstar**2+bad**2
                        le(sq(tx),ordered)
                        if ordered>1.e-8:
                            ordered_costs.append(sq(tx)/ordered)
                        if bad<=1:
                            bound = abs(db)+min((b@n)**2,(b@n)*bad**.5)
                            if bound>1.e-8:
                                small.append(abs(dx)/bound)
    assert len(small)>100 and len(ratios)>100
    assert band_pairs==56*2*(1+7*9)
    assert active_pairs>50 and mixed_cases>250 and len(ordered_costs)>100
    print("Band pairs",band_pairs,"nonzero two-hole tests",active_pairs,
          "nonzero reversed mixed blocks",mixed_cases)
    print("Lemma 5 (19), maximum nontrivial ratio %.6f"%max(ordered_costs))
    print("Exterior-state tests",total,"ensembles,",total*8*2,"compression and test choices")
    print("Identities through tolerance 4e-10:",len(discrepancies))
    print("Active and full bounds (3), maximum nontrivial ratio %.6f"%max(ratios))
    print("Mixed estimate (6), sampled ratio for b<=1 %.6f (diagnostic only)"%max(small))


if __name__=='__main__':
    exact()
    audit()
    print("PASS. The continuum estimates are assumptions of the conditional result.")
