"""Verify the restricted odd Hessian and both one-member slopes.

Run with python -I -B check_slopes.py. An optional argument supplies the
path to the matching check_response.py if the two papers are not siblings.
"""
import hashlib
import importlib.util
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")
here = Path(__file__).resolve()
src = Path(sys.argv[1]) if len(sys.argv) == 2 else here.parents[1]/"response"/"check_response.py"
digest = hashlib.sha256(src.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
if digest != "e0ce31167c5b9dd25e78697edf0214f92e4da5363c43182886cc68a6228ad41d":
    raise ValueError("use the check_response.py in commit 21b50bc")
spec = importlib.util.spec_from_file_location("response_inputs", src)
r = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r)
r.hessian()
I, sqrt = r.I, r.sqrt
x, y, u, v, A, B, T, D = r.x, r.y, r.u, r.v, r.A, r.B, r.T1, r.D1
A1, B1, C1 = r.A1, r.B1, r.C1
cols, odd = r.block((0, 0, 1))


def state(*indices):
    used = set()
    arr = list(cols)
    for j in indices:
        k, vec = odd[j]
        if k in used:
            return {}
        arr[k] = vec
        used.add(k)
    return r.wedge(arr)


def square(t):
    return t*t


def det(a, b, d):
    return a*d-b*b


def pos(a, b, d):
    assert a > 0 and det(a, b, d) > 0


for k in range(5):
    r.close(r.real(state(k), r.H, state(5)), 0, "phi conjugate")
    r.close(r.real(state(), r.H, state(k, 5)), 0, "phi ordinary")
phi = r.real(state(5), r.H, state(5))
assert phi > I(".0017")
p, q, s = T+y*D+v*x*x-2*v*x, u*A+v*x*B, r.aux(x)+v*x*(1-y)
a, b, d = 1-x, -B, -(2-y)
pos(p, q, s)
assert det(a, b, d) < 0


def transverse(t):
    return (p+t*a, q+t*b, s+t*d)


ip, im = r.hull(".07470356", ".07470357"), r.hull(".00020598", ".00020599")
pos(*transverse(-ip))
assert det(*transverse(I(".00020598"))) > 0
assert det(*transverse(I(".00020599"))) < 0
l = sqrt(x/(1-y))
assert l < 1
real_loss = (A1*l*l-2*C1*l+B1)/(1-l*l)
assert real_loss > I(".0019")
pos(A1+im, -v*A, B1-im)
lp = (A1-B1+sqrt(square(A1+B1)-4*square(v*A)))/2
assert I(".07470356") < lp < I(".07470357")
assert v*A/(B1+lp) < 1 and lp-r.trial > I(".000815")
lo, hi = r.Q(".00020598"), r.Q(".00020599")
for _ in range(54):
    m = (lo+hi)/2
    val = det(*transverse(I(m)))
    if val > 0:
        lo = m
    else:
        assert val < 0
        hi = m
print("reference interval inputs", digest[:12])
for name, val in (("phi", phi), ("real constrained loss", real_loss),
                  ("lambda plus", lp), ("lambda minus", r.hull(lo, hi)),
                  ("lower bound for plus minus tau", lp-r.trial)):
    print(name, val.show(17))
print("all restricted quadratic comparisons passed")
