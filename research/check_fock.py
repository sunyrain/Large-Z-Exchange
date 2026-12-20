"""Exact finite tests for Fock-Response.tex, using only the standard library.

Perturb four fermions on eight sites, reduce the state to four sites,
and compare every block entry with the exterior lift of a pair transition.
A separate finite calculation tests the hole/particle channel and the
selection of the pure six-field coefficient. No continuum estimate is tested.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def subsets(j):
    return tuple(t for n in range(len(j)+1) for t in combinations(j, n))


def minus(j, i):
    return tuple(x for x in j if x not in i)


def merge(i, j):
    return tuple(sorted(i+j))


def sign(i, j):
    return (-1)**sum(a > b for a in i for b in j)


def det(x):
    if not x:
        return 1
    return sum((-1)**k * a * det([row[:k]+row[k+1:] for row in x[1:]])
               for k, a in enumerate(x[0]))


def minor(m, i, j):
    return det([[m[a, b] for b in j] for a in i])


def rotate(case):
    """Integer numerator of an orthogonal matrix with common denominator d."""
    sites = range(8)
    q = {(x, j): int(x == j) for x, j in product(sites, repeat=2)}
    d = 1
    for stage, (a, b, c) in enumerate(((3, 4, 5), (5, 12, 13),
                                       (8, 15, 17), (4, 3, 5))):
        step = (1, 2, 4, 2)[stage]
        d *= c
        for x in sites:
            if x & step:
                continue
            y = x ^ step
            r, s = (a, b) if (case+stage+x) % 3 else (b, a)
            s *= (-1)**((case*x+stage+1)*(x+1) % 3)
            for j in sites:
                f, g = q[x, j], q[y, j]
                q[x, j], q[y, j] = r*f-s*g, s*f+r*g
    for i, j in product(sites, repeat=2):
        require(sum(q[x, i]*q[x, j] for x in sites) == d*d*(i == j),
                "orthogonal spin orbitals")
    return q, d


def trace_rule(blocks, keys, modes, inverse=False):
    """CAR contractions with spectator subsets. Inversion alternates signs."""
    out = {}
    for i, j in keys:
        out[i, j] = sum(
            (-1)**(len(r)*inverse)*sign(i, r)*sign(j, r)
            * blocks[merge(i, r), merge(j, r)]
            for r in subsets(minus(minus(modes, i), j)))
    return out


def lift(c, q, r, i, j):
    ans = 0
    for a in combinations(i, r):
        for b in combinations(j, r):
            u, v = minus(i, a), minus(j, b)
            ans += sign(a, u)*sign(b, v)*q[a, b]*minor(c, u, v)
    return ans


def ground_test(case, occupied):
    sites, local, env = tuple(range(8)), tuple(range(4)), tuple(range(4, 8))
    states = tuple(combinations(sites, 4))
    keys = tuple((i, j) for i, j in product(subsets(local), repeat=2)
                 if len(i) == len(j))
    empty = minus(sites, occupied)
    q, d = rotate(case)
    full = {i: tuple(minor(q, x, i) for x in states) for i in states}
    ground = full[occupied]
    require(sum(t*t for t in ground) == d**8, "Slater normalization")
    energy = {i: (i+1)*(-1 if i in occupied else 1) for i in sites}
    w = {(i, j): 1 + (17*i+23*j+3*i*j*j+5*case) % 29
         for i, j in combinations(sites, 2)}
    potential = [sum(w[p] for p in combinations(x, 2)) for x in states]

    def gap(a, b):
        return sum(energy[i] for i in a)-sum(energy[i] for i in b)

    # Direct ground-vector derivative by the complete many-body spectral sum.
    first = [F(0)]*len(states)
    hits = [0, 0, 0, 0, 0]
    for i, v in full.items():
        if i == occupied:
            continue
        g = gap(i, occupied)
        require(g > 0, "spectral gap")
        prod = sum(a*b*c for a, b, c in zip(ground, potential, v))
        order = len(minus(i, occupied))
        hits[order] += bool(prod)
        require(order <= 2 or prod == 0, "two-body selection")
        if prod:
            first = [x - F(prod*y, g*d**12) for x, y in zip(first, v)]
    require(hits[1] and hits[2], "nontrivial singles and doubles")
    psi = dict(zip(states, (F(a, d**4) for a in ground)))
    dot = dict(zip(states, first))
    base, deriv = {}, {}
    for i, j in keys:
        rows = [(i+e, j+e) for e in combinations(env, 4-len(i))]
        base[i, j] = sum(psi[a]*psi[b] for a, b in rows)
        deriv[i, j] = sum(psi[a]*dot[b]+dot[a]*psi[b] for a, b in rows)
    require(sum(deriv[i, i] for i in subsets(local)) == 0, "trace variation")
    m = trace_rule(base, keys, local)
    mp = trace_rule(deriv, keys, local)
    c = {(x, y): F(sum(q[x, i]*q[y, i] for i in occupied), d**2)
         for x, y in product(local, repeat=2)}
    k = {(i, j): mp[i, j] for i, j in keys if len(i) == 1}
    require(all(m[i, j] == minor(c, i, j) for i, j in keys), "base Wick rule")

    # Independently evaluate the two-particle transition matrix. This uses
    # no first-order many-body vector and no reduced pair derivative.
    pairs = tuple(combinations(sites, 2))
    localpairs = tuple(combinations(local, 2))
    wedge = {(x, i): minor(q, x, i) for x, i in product(pairs, repeat=2)}
    t = {p: F(0) for p in product(localpairs, repeat=2)}
    for a in combinations(empty, 2):
        for b in combinations(occupied, 2):
            num = sum(wedge[x, a]*w[x]*wedge[x, b] for x in pairs)
            for i, j in t:
                t[i, j] += F(wedge[i, a]*num*wedge[j, b], d**8*gap(a, b))
    s = {(i, j): -t[i, j]-t[j, i] for i, j in t}
    require(any(s.values()), "nonzero compressed response")
    jet = {(i, j): lift(c, k, 1, i, j) for i, j in keys}
    pair = {(i, j): lift(c, s, 2, i, j) for i, j in keys}
    jblocks = trace_rule(jet, keys, local, True)
    pblocks = trace_rule(pair, keys, local, True)
    require(trace_rule(pblocks, keys, local) == pair, "moment inversion")
    require(any(pair[i, j] for i, j in keys if len(i) == 3), "order three")
    require(pair[local, local], "order four")
    for key in keys:
        require(mp[key] == jet[key]+pair[key], "factorial derivative")
        require(deriv[key] == jblocks[key]+pblocks[key], "density derivative")
    return len(keys), hits[1], hits[2], sum(bool(x) for x in pblocks.values())


def balances():
    count = 0
    for h in range(4):
        for k in range(h+1):
            ell = h-k
            for m, n in product(range(31), repeat=2):
                if m-ell != n-k or m+n+h < 6:
                    continue
                i, j = m+ell, n+k
                if min(i, j) == 0:
                    require(h == 3 and m+n+h == 6, "pure six fields")
                else:
                    powers = (0, 2, 4, 5)
                    require(powers[min(i, 3)]+powers[min(j, 3)] >= 7,
                            "mixed sector power")
                    low_i, low_j = (1, 3) if i == 1 else ((3, 1) if j == 1 else (2, 2))
                    p, q = max(0, low_i-ell), max(0, low_j-k)
                    require(p <= min(m, 2) and q <= min(n, 2), "positive slots")
                    require(p+ell <= 3 and q+k <= 3 and p+ell+q+k >= 4,
                            "sector volume power")
                    require(powers[p+ell]+powers[q+k] >= 7, "truncated sector power")
                count += 1
    for j in range(41):
        for k in range(j+1):
            value = sum((-1)**(j-n)*comb(j, n)*comb(n, k)
                        for n in range(k, j+1))
            require(value == int(j == k), "binomial inversion")
    for degree in range(1, 13):
        h = F(1, 2**degree)
        z, w, limit = h**-18, h**12, h**-3
        require(limit**-1+limit**2*w == h**3+h**6, "initial time split")
        for step in range(2*degree+1):
            s = F(1, 2**(6*step))
            r = F(1, 2**(8*degree-4*step))
            require(r**3*s**2 == w**2, "small-count crossover")
            require(z**-1*h**-9*w == h**21, "double bracket")
            require(h**18 * h**4 / 2**(4*step) <= h**21,
                    "small-count commutator")
    return count


def channel_test():
    """Compare direct dilation with iterated hole derivatives at s = 0."""
    from math import factorial

    modes = (0, 1, 2)
    # Physical holes 0-2, positive modes 3-5, filled auxiliary 6-8.
    # An empty auxiliary is unnecessary on a normally ordered word.
    psi = {x: (-1)**i*(i+2) for i, x in enumerate(combinations(range(6), 3))}
    start = {x+(6, 7, 8): a for x, a in psi.items()}
    d = (F(3, 5), F(5, 13), F(8, 17))
    alpha = (F(4, 5), F(12, 13), F(15, 17))

    def apply(state, x, creation):
        out = {}
        for j, a in state.items():
            if (x in j) == creation:
                continue
            dest = merge((x,), j) if creation else minus(j, (x,))
            out[dest] = sign((x,), j)*a
        return out

    def exp(letters):
        v = psi
        for i, creation in reversed(letters):
            v = apply(v, i, creation)
        return sum(a*psi.get(x, 0) for x, a in v.items())

    def direct(i, s, co, t):
        v = start
        for k in i:
            out = {}
            for x, f in ((k, d[k]*s), (k+3, alpha[k]*t), (k+6, d[k]*co)):
                for j, a in apply(v, x, False).items():
                    out[j] = out.get(j, 0)+f*a
            v = out
        return v

    def ordered(i, j):
        return tuple((x, True) for x in i)+tuple((x, False) for x in reversed(j))

    def terms(word, left=(), right=(), u=F(1)):
        # h hole derivatives, then the positive channel. Record also the
        # positive degree to separate the two pure six-field orientations.
        h = len(left)+len(right)
        i = tuple(x for x, creation in word if creation)
        j = tuple(x for x, creation in reversed(word) if not creation)
        for r in subsets(tuple(x for x in i if x in j)):
            a, b = minus(i, r), minus(j, r)
            c = u*sign(a, r)*sign(b, r)/factorial(h)
            for x in r:
                c *= d[x]**2
            for x in a+b:
                c *= alpha[x]
            positive = tuple((x+3, y) for x, y in ordered(a, b))
            value = c*exp(left+positive+right)
            yield h, len(positive), value, (len(left)+len(a), len(right)+len(b))
        for pos, (x, creation) in enumerate(word):
            sub = word[:pos]+word[pos+1:]
            c = (-1)**pos*d[x]*u
            if creation:
                yield from terms(sub, left, ((x, True),)+right, c*(-1)**(len(word)+1))
            else:
                yield from terms(sub, left+((x, False),), right, c)

    samples = ((F(0), F(1)), (F(3, 5), F(4, 5)), (F(1), F(0)))
    tests = pure = count = 0
    for i, j in product(subsets(modes), repeat=2):
        if len(i) != len(j):
            continue
        poly = {}
        for h, p, value, side in terms(ordered(i, j)):
            if value and min(side) == 0 and h+p == 6:
                require(h == p == 3, "pure six-field charge")
                pure += 1
            poly[h, p] = poly.get((h, p), 0)+value
            count += 1
        for (s, co), (t, _) in product(samples, repeat=2):
            v, w = direct(i, s, co, t), direct(j, s, co, t)
            result = sum(a*w.get(x, 0) for x, a in v.items())
            approx = sum(s**h*t**p*c for (h, p), c in poly.items())
            require(result == approx, "channel Taylor identity")
            tests += 1
    require(pure, "nonzero pure six-field contributions")
    return tests, count, pure


def vacuum_test():
    """Check the signed response and optimal trace norm on two spin modes."""
    modes = (0, 1)
    keys = tuple((i, j) for i, j in product(subsets(modes), repeat=2)
                 if len(i) == len(j))
    moment = {(i, j): -int(len(i) == 2) for i, j in keys}
    residual = trace_rule(moment, keys, modes, True)
    require(trace_rule(residual, keys, modes) == moment, "singlet inversion")
    require([residual[i, i] for i in subsets(modes)] == [-1, 1, 1, -1],
            "vacuum coefficients")
    require(sum(abs(residual[i, i]) for i in subsets(modes)) == 4,
            "matched covariance constant")
    count = 0
    grid = [F(i, 4) for i in range(-6, 11)]
    for x, y, z in product(grid, repeat=3):
        # K = [[x,z],[z,y]] and the residual one-particle block is I-K.
        t = x+y
        determinant = (1-x)*(1-y)-z*z
        norm_squared = (1-x)**2+(1-y)**2+2*z*z+2*abs(determinant)
        require(norm_squared >= (2-t)**2 and abs(t-1)+abs(2-t)+1 >= 2,
                "trace lower bound")
        if x == y == 1 and z == 0:
            require(norm_squared == 0 and abs(t-1)+1 == 2,
                    "optimal admissible shift")
        count += 1
    return count


if __name__ == "__main__":
    for case, occupied in enumerate(((0, 1, 2, 3), (0, 2, 5, 7), (0, 1, 4, 6))):
        n, singles, doubles, nonzero = ground_test(case, occupied)
        print(f"FockResponse {occupied} passed {n} moment and {n} state entries, "
              f"{singles} singles, {doubles} doubles, {nonzero} nonzero lift entries.")
    tests, terms, pure = channel_test()
    print(f"FockResponse passed {tests} channel tests with {terms} terms, "
          f"{pure} nonzero pure six-field summands and {balances()} sector cases.")
    print(f"FockResponse passed {vacuum_test()} vacuum tangent tests.")
