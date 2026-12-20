"""Exact finite checks for Nuclear-Windows.tex.

Use Python integers and rationals, and symbolic radial identities. The
continuum estimates and the analytic assumptions are outside this script.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb

import sympy as sp


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def field(vec, weights, create=False):
    """Real exterior-algebra field in the basis of increasing subsets."""
    out = [0] * len(vec)
    for mask, value in enumerate(vec):
        if not value:
            continue
        for i, coeff in enumerate(weights):
            if coeff and bool(mask & (1 << i)) != create:
                sign = (-1) ** ((mask & ((1 << i) - 1)).bit_count())
                out[mask ^ (1 << i)] += coeff * sign * value
    return out


def diagonal(vec, values):
    return [x * y for x, y in zip(vec, values)]


def sub(x, y):
    return [a - b for a, b in zip(x, y)]


def norm2(x):
    return sum(a*a for a in x)


def car_balls():
    n = 7
    masks = range(1 << n)
    f = [3, -5, 0, 2, -2, 1, 4]
    psi = [((11*i + 13) % 37) - 18 for i in masks]
    af, acf = (field(psi, f, b) for b in (False, True))
    require(norm2(af) + norm2(acf) == norm2(f)*norm2(psi), "CAR norm")
    raw, centred = {}, {}
    for ball in masks:
        count = [(mask & ball).bit_count() for mask in masks]
        pair = [comb(m, 2) for m in count]
        local = [a if ball & (1 << i) else 0 for i, a in enumerate(f)]
        ap = field(psi, local)
        W = diagonal(psi, pair)
        remove = sub(field(W, f), diagonal(af, pair))
        insert = sub(diagonal(acf, pair), field(W, f, True))
        require(remove == diagonal(ap, count), "removal commutator")
        require(insert == field(diagonal(psi, count), local, True),
                "insertion commutator")
        bound = norm2(local)*norm2(diagonal(psi, count))
        require(max(norm2(remove), norm2(insert)) <= bound, "uncentred bound")
        mass = norm2(psi)
        mu = sum(a*a*b for a, b in zip(psi, count))
        zero = [mass*k-mu for k in count]
        var_vec = diagonal(psi, zero)
        variance = norm2(var_vec)
        factorial = sum(a*a*b*(b-1) for a, b in zip(psi, count))
        require(mass*factorial-mu**2 == (variance//mass)-mu*mass and
                variance % mass == 0, "variance identity")
        require(mu**2-mass*factorial <= min(mu*mass, mu**2), "indirect")
        rem0 = diagonal(ap, zero)
        ins0 = field(var_vec, local, True)
        require(rem0 == sub(field(var_vec, local), [mass*x for x in ap]),
                "missing central annihilator")
        require(norm2(ins0) <= norm2(local)*variance, "centred bound")
        raw[ball] = remove+insert
        centred[ball] = rem0+ins0

    disjoint = 0
    for b, c in combinations(masks, 2):
        if b & c:
            continue
        disjoint += 1
        for table in (raw, centred):
            require(norm2(sub(table[b], table[c])) ==
                    norm2(table[b])+norm2(table[c]), "odd summation")
    require(2*disjoint+1 == 3**n, "exhaustive disjoint pairs")
    require(not any(field(af, f)), "removed mode stays empty")
    return len(masks), disjoint


def geometry():
    t, d, r, a = sp.symbols("t d r a", positive=True)
    overlap = (4*t+d)*(2*t-d)**2/12
    require(sp.integrate(overlap/t**5, (t, d/2, sp.oo)) == 1/d,
            "ball normalization")
    require(sp.integrate(4*t**3/3/t**5, (t, d, sp.oo)) == 4/(3*d),
            "long distance coincidence")
    E, ell = sp.symbols("E ell", real=True)
    u = sp.Function("u")(r)
    potential = 2*E+2/r-ell*(ell+1)/r**2
    ode = {u.diff(r, 2): -potential*u}
    flux = u.diff(r)**2+(2*E+2/r-ell**2/r**2)*u**2
    require(sp.simplify(flux.diff(r).subs(ode)*r**2 -
                        ell*(u**2).diff(r)-(-2+2*ell**2/r)*u**2) == 0,
            "angular tail")
    current = -(u**2).diff(r)/2+(-ell/r+1/ell)*u**2
    require(sp.simplify(flux.diff(r).subs(ode)+2*ell*current/r**2) == 0,
            "telescoping sign")
    virial = r*flux-ell*u**2/r
    require(sp.simplify(virial.diff(r).subs(ode)-u.diff(r)**2 -
                        (2*E+ell*(ell+1)/r**2)*u**2) == 0,
            "radial virial")
    phase = sp.Function("theta")(r)
    packet = sp.exp(sp.I*phase)*u
    carrier = sp.exp(-sp.I*phase)*(-packet.diff(r, 2)/2+(a-1/r)*packet)
    error = -u.diff(r, 2)/2-sp.I*u.diff(r)*phase.diff(r) - \
        sp.I*u*phase.diff(r, 2)/2
    require(sp.simplify((carrier-error).expand().subs(
        phase.diff(r)**2, 2*(1/r-a))) == 0, "two cutoff derivatives")


def removal_and_mixing():
    # Trace over one electron. A diagonal pair observable sees a surviving
    # pair precisely when neither member was removed.
    small = 0
    for n in range(2, 10):
        h = [(-1)**j * (1+2*j) for j in range(n)]
        v = {(j, k): (j-k)**2 for j, k in combinations(range(n), 2)}
        for subset in range(1 << n):
            used = [j for j in range(n) if subset & (1 << j)]
            if len(used) < 2:
                continue
            def energy(labels):
                return (sum(h[j] for j in labels),
                        sum(v[pair] for pair in combinations(labels, 2)))
            H, W = energy(used)
            avg = sum(sum(energy([j for j in used if j != i])) for i in used)
            z = len(used)-1
            require(avg == z*H+(z-1)*W <= z*(H+W), "ionization energy")
            small += 1
    for n in range(1, 33):
        a = F(n, 32)
        require(F(19, 10)*a-(1-a)*a/10 >= F(9, 5)*a, "mixture")
    return small


def powers():
    # Each number is an exponent of Z. All endpoint decisions are exact.
    for k in range(61):
        R = F(k, 180)
        a = -F(1, 3)-R
        require(a >= -F(2, 3) and a+R <= 0, "transfer scale")
        require(a+5*R/2 == -F(1, 3)+3*R/2, "comparable sum")
        require((a+5*R/2 < 0) == (R < F(2, 9)), "energy exponent")
        require((-F(2, 3)+5*R/2 < 0) == (R < F(4, 15)), "ground exponent")
        if R > F(2, 9):
            M = (R-F(2, 9))/2
            require(M-R/2 == -F(1, 9) and
                    -F(2, 3)-M+3*R/2 <= -F(1, 6)-M and
                    F(1, 3)+M-3*R/2 == F(2, 9)-R < 0, "packet")
    for j in range(1, 101):
        B = F(2, 6*j+3)
        require(3*B/2 == 1-3*j*B == F(1, 2*j+1), "conditional rate")
    require(-1+F(1, 6) == -1+F(1, 3)-F(1, 6) == -F(5, 6),
            "centred field")


def main():
    balls, pairs = car_balls()
    print(f"PASS  {balls} subsets and {pairs} disjoint pairs on seven modes, "
          "both commutators and the centred versions")
    geometry()
    print("PASS  Coulomb overlap and coincidence integral, angular tail, "
          "virial and packet residual")
    trials = removal_and_mixing()
    print(f"PASS  {trials} removal identities, empty orbital and 32 mixtures")
    powers()
    print("PASS  61 observation exponents, 100 conditional rates, mean-field error")


if __name__ == "__main__":
    main()
