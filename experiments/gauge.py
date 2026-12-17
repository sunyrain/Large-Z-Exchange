"""A radial divergence that redistributes the exchange correction at zero total cost.

Raw energies, self-consistent potentials and all chemistry scores remain unchanged.
Only the smooth TF reference has the stated weak limit. The orbital density is an
additional numerical comparison, with all spatial integrals evaluated in weak form.
"""
from math import pi, log
import numpy as np
from threadpoolctl import threadpool_limits
from annuli import RADII, cutoff, weights, flux
from exchange import LZ17_H
from extend_annuli import CHARGES, LABELS, LEFT, RIGHT, meshes, rank
from projector import orbitals, screen
from references import A, fields, read_csv
from summarize import save


def derivatives(x):
    # dphi/ds with s=log x. Use the exact transition derivative on its support.
    changes = []
    for r in RADII:
        v = x/r
        w = cutoff(v)
        t = np.clip(v-1., 1.e-12, 1.-1.e-12)
        changes.append(-v*w*(1-w)*(1/t**2 + 1/(1-t)**2))
    d = np.array([changes[0], *np.diff(changes, axis=0), -changes[-1]])
    assert np.max(abs(d.sum(0))) < 1.e-12
    return d


def transfer(x, p, field, ds):
    # The weak form of (3/2pi) div(log(1+1/p) grad V), where field = x² V'.
    # Zero derivative has zero continuous extension even when the logarithm diverges.
    q = np.log1p(np.divide(1., p, out=np.zeros_like(p), where=p > 0.))
    addition = -6*ds*(derivatives(x) @ (q*field))
    assert np.isfinite(addition).all() and abs(addition.sum()) < 5.e-10
    return addition


def smooth(solution):
    s = np.linspace(-60, 18, 78001)
    x = np.exp(s)
    y, dy = solution(np.maximum(s, -20.))
    y[s < -20.], dy[s < -20.] = 0., 0.
    h = np.exp(y)
    field = h*(1-dy)
    expect = np.array([1., 0., 0., 0., 0.])-flux(solution)
    np.testing.assert_allclose(-.001*derivatives(x) @ field, expect, atol=1.e-8)
    parts = weights(x)
    rows = []
    for z in (*CHARGES, 10**6, 10**9, 10**12, 10**15, 10**18):
        eps = z**(-2/3)
        p = A*eps*(1-dy)**2/(x*h)
        raw = 432*.001/eps * (parts @ (x*h*h*LZ17_H.increment(p)))
        diff = transfer(x, p, field, .001)
        for i, k in enumerate(LABELS):
            rows.append(dict(Z=z, region=k, plain=raw[i], shift=diff[i], adjusted=raw[i]+diff[i],
                             shift_target=4*expect[i], target=17*(i == 0)+4*expect[i]))
    save("gauge_tf.csv", rows)
    last = [r for r in rows if r["Z"] >= 10**15]
    for region in LABELS:
        lo, hi = [r for r in last if r["region"] == region]
        a = (hi["adjusted"]-lo["adjusted"])/log(hi["Z"]/lo["Z"])
        assert abs(a-hi["target"]) < 5.e-6, (region, a, hi["target"])


def projected(solution):
    plain = {int(r["Z"]): r for r in read_csv("high_density.csv") if r["model"] == LZ17_H.name}
    exact = {int(r["Z"]): r for r in read_csv("extended_exchange.csv")}
    rows, grids = [], []
    for z in CHARGES:
        steps, occ, _ = meshes(solution, z)
        values = []
        for ds in steps[1:]:
            s = np.linspace(LEFT, RIGHT, round((RIGHT-LEFT)/ds)+1)[1:-1]
            x = np.exp(s)
            shells, _, _ = orbitals(z, x, np.exp(solution(s)[0]), ds)
            shells = [shells[l][:n] for l, n in enumerate(occ)]
            n, vol, p, _, grad = fields(shells, x, ds, signed=True)
            assert abs(n@vol-rank(occ)) < 1.e-6
            x = np.cbrt(vol/(4*pi*ds))
            field = -(3*pi*pi/z)**(2/3)/3*x*grad/np.cbrt(n)
            addition = transfer(x, p, field, ds)
            values.append(addition)
            grids.append(dict(Z=z, ds=ds, **dict(zip(LABELS, addition, strict=True))))
        diff = (4*values[1]-values[0])/3
        for i, k in enumerate(LABELS):
            raw = float(plain[z][k])
            rows.append(dict(Z=z, region=k, plain=raw, shift=diff[i], adjusted=raw+diff[i],
                             fock=float(exact[z][k]), mesh_change=values[1][i]-values[0][i]))
        print(z, "change in total", sum(diff), "core shift", diff[0], flush=True)
    save("gauge_meshes.csv", grids)
    save("gauge_projected.csv", rows)


if __name__ == "__main__":
    with threadpool_limits(1):
        sol, _ = screen()
        smooth(sol)
        projected(sol)
