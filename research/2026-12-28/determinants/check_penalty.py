"""Reproduce the finite identities of The Exact Determinant Penalty.
Only the Python standard library is used. No file or network inputs.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


a = Q(1960489, 839808)
h = Q(2006759, 839808)
h3 = Q(706213, 279936)
c, u, v = Q(5, 64), Q(15, 512), Q(27, 2560)
w = u+v
assert c == h3+a-2*h
cases = [
    ('C', 0, w, 3, 1, '0.0130298', '0.0130299', '0.0091426792'),
    ('R', 0, w, 4, 1, '0.0128554', '0.0128555', '0.0091476991'),
    ('L', w, 2*u, 4, 2, '0.0065007', '0.0065008', '0.0094665466'),
]


# The rational spin-orbital matrix. Bit 0 is 2s up, bit 1 is 2s down.
# The three Cartesian 2p modes follow in pairs of up, down.
def sign(a):
    if len(set(a)) < len(a):
        return 0
    return (-1)**sum(i > j for i, j in combinations(a, 2))


def changed(b, remove, insert):
    a = list(b)
    s = 1
    for k in remove:
        if k not in a:
            return None, 0
        s *= (-1)**a.index(k)
        a.remove(k)
    t = tuple(insert)+tuple(a)
    return tuple(sorted(t)), s*sign(t)


def coulomb(i, j, k, l):
    if i == j == k == l == 0:
        return Q(77, 512)
    if i*j*k*l:
        return Q(447, 2560)*(i == j and k == l) + v*((i == k and j == l)+(i == l and j == k))
    if i == j and k == l:
        return Q(83, 512)
    if (i == k and j == l) or (i == l and j == k):
        return u
    return 0


keys = list(combinations(range(8), 3))
assert len(keys) == 56
core_s, core_p = 2*Q(17, 81)-Q(16, 729), 2*Q(59, 243)-Q(112, 6561)


def shell_column(b):
    col = dict.fromkeys(keys, Q(0))
    col[b] = Q(5, 8) + sum(core_s if i < 2 else core_p for i in b)
    for i, j, k, l in product(range(4), repeat=4):
        val = coulomb(i, j, k, l)
        if not val:
            continue
        for p, q in product(range(2), repeat=2):
            z, sg = changed(b, (2*j+p, 2*l+q), (2*i+p, 2*k+q))
            if sg:
                col[z] += sg*val/2
    return col


def sector_column(b):
    col = dict.fromkeys(keys, Q(0))
    n = sum(i < 2 for i in b)
    col[b] = [h3, h, a][n]
    if n < 2:
        for i, j in combinations(range(3), 2):
            val = u if b[i] < 2 else v
            col[b] += val
            z = list(b)
            z[i], z[j] = (b[i]//2)*2+b[j]%2, (b[j]//2)*2+b[i]%2
            sg = sign(z)
            if sg:
                col[tuple(sorted(z))] -= val*sg
    for i, j in product(range(4), repeat=2):
        if i == j == 0:
            continue
        val = u if i*j == 0 else v
        z, sg = changed(b, (2*i, 2*i+1), (2*j, 2*j+1))
        if sg:
            col[z] += sg*val
    return col


H = {b: shell_column(b) for b in keys}
assert all(col == sector_column(b) for b, col in H.items())
assert all(H[d][b] == H[b][d] for b in keys for d in keys)
print('All 3136 entries agree between the full integrals and the spin-sector formulas.')


# Homogeneous coefficient checks with Gaussian integer arithmetic.
# Occupied columns are s up + X b1, s down + Y b2, and 2p_z up.
# In C the unnormalized circular spinors below have length sqrt(2).
def construction(row):
    case, alpha, beta, k, m = row[:5]
    if case == 'C':
        modes1, modes2 = [(3, 0), (5, 3)], [(2, 0), (4, 1)]
    elif case == 'R':
        modes1, modes2 = [(3, 0)], [(2, 0)]
    else:
        modes1, modes2 = [(2, 2)], [(3, 0)]
    vec = []
    for i, j in product(range(2), repeat=2):
        for (d, phase1), (f, phase2) in product(modes1 if i else [(0, 0)],
                                                 modes2 if j else [(1, 0)]):
            b = (d, f, 6)
            assert sign(b)
            vec.append((i, j, tuple(sorted(b)), phase1+phase2+2*(sign(b) < 0)))
    ans = {(0, 0): a, (2, 0): h+beta, (0, 2): h+alpha,
           (1, 1): -2*m*u, (2, 2): h3+k*v}
    norm = {(0, 0): 1, (2, 0): 1, (0, 2): 1, (2, 2): 1}
    for i, j in product(range(3), repeat=2):
        re = im = count = 0
        for (p, q, b, r), (P, Q1, d, R) in product(vec, repeat=2):
            if (p+P, q+Q1) != (i, j):
                continue
            phase = (r-R) % 4
            re += H[b][d]*(1, 0, -1, 0)[phase]
            im += H[b][d]*(0, 1, 0, -1)[phase]
            if b == d:
                assert phase == 0
                count += 1
        scale = 2**((i+j)//2) if case == 'C' else 1
        assert im == 0 and re == scale*ans.get((i, j), 0)
        assert count == scale*norm.get((i, j), 0)
    print(case, 'trial determinants match all norm and energy coefficients.')


for row in cases:
    construction(row)


# Outward rounding with rational endpoints. Only sqrt is rounded.
class Box:
    def __init__(self, a, b=None):
        if isinstance(a, Box):
            self.a, self.b = a.a, a.b
        else:
            self.a = Q(a)
            self.b = self.a if b is None else Q(b)
        assert self.a <= self.b

    def __neg__(self):
        return Box(-self.b, -self.a)

    def __add__(self, other):
        o = Box(other)
        return Box(self.a+o.a, self.b+o.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Box(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        o = Box(other)
        p = (self.a*o.a, self.a*o.b, self.b*o.a, self.b*o.b)
        return Box(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = Box(other)
        assert o.a > 0
        return self*Box(1/o.b, 1/o.a)

    def __rtruediv__(self, other):
        return Box(other)/self

    def __lt__(self, other):
        return self.b < Box(other).a

    def __gt__(self, other):
        return self.a > Box(other).b

    def bounds(self, digits=16):
        n = 10**digits
        l, r = self.a*n//1, -((-self.b)*n//1)
        assert 0 <= l <= r < n
        return f'[0.{str(l).zfill(digits)},0.{str(r).zfill(digits)}]'


def sqrt(v):
    y, scale = Box(v), 10**44
    assert y.a >= 0
    lo, hi = (isqrt(k*scale**2//1) for k in (y.a, y.b))
    assert Q(lo, scale)**2 <= y.a <= y.b < Q(hi+1, scale)**2
    return Box(Q(lo, scale), Q(hi+1, scale))


ec = (16493659-sqrt(733174301809))/6718464
cc = 2*(sqrt(733174301809)-809747)*(sqrt(733174301809)-809747)/(393660**2)
q0 = 2*cc/(1+cc)
assert 0 < q0 < 1
print('q*', q0.bounds())


def calibrate(row):
    name, alpha, beta, k, m, lo, hi, printed = row

    def values(z):
        L = c+k*v+2*z
        b = m*u - sqrt((z+alpha)*(z+beta))
        assert 0 < 2*b < L
        mu = 2*b*b/(L+sqrt(L*L-4*b*b))
        d = z-mu
        r = sqrt((z+alpha)/(z+beta))
        t = 2*b/(L+sqrt(L*L-4*b*b))
        assert 0 < r < 1 and 0 < t < 1 and 0 < mu and 0 < d
        x, y = (t*r)/(1+t*r), t/(r+t)
        return x+y, d, mu, x, y

    lo, hi = Q(lo), Q(hi)
    values(Box(lo, hi))
    assert values(Box(lo))[0] > q0 and values(Box(hi))[0] < q0
    for _ in range(55):
        md = (lo+hi)/2
        q = values(Box(md))[0]
        if q > q0:
            lo = md
        else:
            assert q < q0
            hi = md
    z = Box(lo, hi)
    q, d, mu, x, y = values(z)
    assert q.a < q0.a and q0.b < q.b
    assert 0 < x < y < 1
    if name in ('C', 'R'):
        assert d > Q('.01278') and mu > Q('.0000684') and c+2*d > Q('.10368')
    kap = a-ec+(h-a-d)*q0-mu
    assert Q(printed)-Q(1, 2*10**10) < kap < Q(printed)+Q(1, 2*10**10)
    for label, b in [('z', z), ('d', d), ('mu', mu), ('x', x), ('y', y), ('penalty', kap)]:
        print(name, label, b.bounds())
    return kap


kc, kr, kl = map(calibrate, cases)
assert kc < kr < kl
print('R minus C', (kr-kc).bounds())
print('L minus R', (kl-kr).bounds())

# Rational comparisons used to localize and complete the square.
d, p = Q('.01278'), Q('.0000684')
C, R, T = Q('.10368'), Q('.65'), Q('.82')
s = Q('.22')
assert u/v == Q(25, 9)
assert v*T/(1-T*T) < u
assert d+u*T*T/(1+T*T)+v/2 > sqrt(u*u+v*v/4)
assert (d+w)*R > (u-sqrt(C*p))
assert d+(d+w)*R*R-2*(u-sqrt(C*p))*R > 0
assert d*(d+w+C*s/(1+R*R)) > u*u
assert sqrt(w*w+4*u*u)-w < 2*Q('.01551')
assert C*Q('.027') > Q('.01551')-d
assert 1-s*Q('1.027') > Q('.774')
assert s*Q('.027') < Q('.774')*Q('.088')**2
assert (1-R*R)/R > Q('.888')
assert (u/v)*(1-R*R)/(1+R*R)-Q('1.027') > Q('.09')
a0 = Q('.888')-4*Q('.088')
b0 = u/v-R-5*Q('.088')
off = R+3*Q('.088')
assert a0 > 0 and a0*b0-off*off > 0
assert c > 2*v and u > v
print('All supporting-line, interval and spin-cost tests passed.')
