"""Rational checks for Four determinants for the angular response.

No dependencies beyond the standard library.  Run with assertions enabled.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")

pairs = [(0, 1), (0, 2), (1, 2)]
E = [tuple(F(i == j) for i in range(3)) for j in range(3)]


def qform(w, coeff):
    return sum(coeff[k] * w[i] * w[j] for k, (i, j) in enumerate(pairs))


def split(p, i, j, r):
    return (p, tuple((1-r)*E[i][k]+r*E[j][k] for k in range(3)))


def tilted(a, b, c, d):
    """Here all means are positive and a >= b+c. Return weights and squares."""
    q = a*d[1]/(d[0]+d[1])
    if q > a-c:
        _, (u, v, t), plan = tilted(a, c, b, (d[1], d[0], d[2]))
        return "right", (v, u, t), [(p, (w[1], w[0], w[2])) for p, w in plan]
    if q >= b:
        return "middle", (q, a-q, F(0)), [
            split(1-d[2], 0, 1, q/a), (d[2], E[2])]
    r = a*d[1]+b*d[2]
    return "left", (r, a-r, b-r), [
        split(d[1]*a/r, 0, 1, r/a), split(d[2]*b/r, 0, 2, r/b)]


def classify(d, lengths, coeff):
    a, b, c = lengths
    if not a:
        assert min(coeff) >= 0
        return "axes", 3, list(zip(d, E))
    if a < b+c:
        # The Gram determinant for sides b,c and opposite side a.
        assert min(lengths) > 0 and 4*b*b*c*c > (b*b+c*c-a*a)**2
        return "triangle", 4, [(F(1), d)]
    if a == b+c and max(coeff) <= 0:
        # Check the collinear variance identity. The basis in Section 2
        # requires only a traceless compression. Verify the linear data.
        v = (F(0), a, b)
        mean = sum(x*y for x, y in zip(d, v))
        assert sum(x*(y-mean) for x, y in zip(d, v)) == 0
        assert qform(d, coeff) == mean**2-sum(x*y*y for x, y in zip(d, v))
        return "collinear", 3, [(F(1), d)]
    assert max(coeff) > 0 or (a > b+c and 4*b*b*c*c < (b*b+c*c-a*a)**2)
    name, t, plan = tilted(a, b, c, d)
    assert min(t) >= 0
    # Independently list ALL points where the edge squares vanish.
    contacts = {E[i] for i in range(3) if t[i] == 0}
    for k, (i, j) in enumerate(pairs):
        s = t[i]+t[j]
        assert s > 0 and s*s+coeff[k] >= 0
        if s*s+coeff[k] == 0 and t[i]*t[j] > 0:
            contacts.add(split(F(1), i, j, t[i]/s)[1])
    assert {w for p, w in plan} == contacts and len(contacts) == 2
    for p, w in plan:
        assert qform(w, coeff)+sum(u*u*x for u, x in zip(t, w)) == 0
    assert sum(p*qform(w, coeff) for p, w in plan) == -sum(
        u*u*x for u, x in zip(t, d))
    return name, 3 if name == "middle" else 4, plan


def sign_test(plan, number):
    count = 0
    for p, w in plan:
        active = [i for i, x in enumerate(w) if x]
        signs = [(1,)+s for s in product([-1, 1], repeat=len(active)-1)]
        count += len(signs)
        for i, j in pairs:
            if i in active and j in active:
                assert sum(s[active.index(i)] * s[active.index(j)] for s in signs) == 0
    assert count == number


def contact_tests():
    hist = Counter()
    for a, b, c in product(range(5), repeat=3):
        if a < max(b, c):
            continue
        lengths = tuple(map(F, (a, b, c)))
        for co in product(*[[-l*l] if l else [F(0), F(1), F(5)] for l in lengths]):
            for i in range(1, 8):
                for j in range(1, 9-i):
                    d = (F(i, 9), F(j, 9), F(9-i-j, 9))
                    mode, number, plan = classify(d, lengths, co)
                    assert sum(p for p, _ in plan) == 1
                    assert all(p > 0 and min(w) >= 0 and sum(w) == 1 for p, w in plan)
                    assert all(sum(p*w[k] for p, w in plan) == d[k] for k in range(3))
                    if mode != "collinear":
                        sign_test(plan, number)
                    hist[mode, number] += 1
    assert len(hist) == 6
    print("full-rank rational contact tests", sum(hist.values()))
    for key, value in sorted(hist.items()):
        print(*key, value)


def loss_test():
    # Both identities have degree at most four after s=6v^2-4v+1.
    # Five distinct rational evaluations suffice.
    for k in range(5):
        v = F(k, 7)
        s, p = 6*v*v-4*v+1, v*v*(1-2*v)
        poly = 243*s*s-144*s+13+243*p
        assert (7*s-F(17, 9))**2-((1+s)**2-48*p) == F(16, 81)*poly
        assert poly == (9*v-4)**2*(108*v*v-54*v+7)
    assert 54**2 < 4*108*7
    o = [[F(2, 3)-F(i == j) for j in range(3)] for i in range(3)]
    assert all(sum(o[i][k]*o[j][k] for k in range(3)) == (i == j)
               for i, j in product(range(3), repeat=2))
    fourth = sum(x**4 for row in o for x in row)
    loss = -F(1, 2)+fourth/6+F(1, 3)
    assert fourth == F(11, 9) and loss == F(1, 27)
    print("orthogonal fourth-power minimum", fourth, "example loss", loss)


def congruence():
    # A rational gamma in place of the physical constant.
    # Signed rational unit normals allow a fully rational matrix check.
    count = 0
    for a, b in product(range(1, 6), repeat=2):
        base = sorted([F(2*a, 1+a*a+b*b), F(2*b, 1+a*a+b*b),
                       F(a*a+b*b-1, 1+a*a+b*b)], reverse=True)
        assert sum(x*x for x in base) == 1 and base[0]**2 >= F(1, 3)
        gamma = F(27, 1000)
        for n, k in product(range(998, 1003), repeat=2):
            scale = [F(1), F(n, 1000), F(k, 1000)]
            m = [1-(1-gamma)*u*u*(1-x*x) for u, x in zip(scale, base)]
            avg = [[F(0) for j in range(3)] for i in range(3)]
            for r, s in product([-1, 1], repeat=2):
                e = [base[0], base[1]*r, base[2]*s]
                v = [x/u for x, u in zip(e, scale)]
                B = [[(i == j)-(1-gamma)*scale[i]*scale[j]*
                      ((i == j)-e[i]*e[j]) for j in range(3)] for i in range(3)]
                for i in range(3):
                    assert sum(B[i][j]*v[j] for j in range(3)) == v[i]
                    for j in range(3):
                        avg[i][j] += B[i][j]/4
            assert all(avg[i][j] == (i == j)*m[i]
                       for i, j in product(range(3), repeat=2))
            count += 1
    print("exact mean and unit eigenline corrections", count)


if __name__ == "__main__":
    contact_tests()
    loss_test()
    congruence()
