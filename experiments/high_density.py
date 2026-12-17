"""GGA and kinetic-density exchange on the same high-charge occupied TF shells.

The Fock comparator is the independent pair integral in extended_exchange.csv.
"""
from math import pi, log
import numpy as np
from threadpoolctl import threadpool_limits
from annuli import weights
from extend_annuli import CHARGES, LABELS, LEFT, RIGHT, meshes, rank
from exchange import MODELS, CX, Model, MU_PBE
from orbital import ORBITAL
from projector import orbitals, screen
from references import fields, read_csv
from summarize import save


def evaluate(solution, z, ds, occ):
    s = np.linspace(LEFT, RIGHT, round((RIGHT-LEFT)/ds)+1)[1:-1]
    x = np.exp(s)
    shells, _, _ = orbitals(z, x, np.exp(solution(s)[0]), ds)
    shells = [shells[l][:n] for l, n in enumerate(occ)]
    assert tuple(len(g) for g in shells) == occ
    n, vol, p, iso = fields(shells, x, ds)
    assert abs(n@vol-rank(occ)) < 1.e-6
    y = np.cbrt(vol/(4*pi*ds))
    wt = weights(y) * (CX*(108*pi*pi*z**(-2/3))*vol*n**(4/3))
    vals = {m.name: wt @ m.increment(p) for m in MODELS}
    for m in ORBITAL:
        vals[m.name] = wt @ ((1-iso)*m.base.increment(p) + iso*m.calibrated.increment(p))
    vals["PBE-alpha2"] = wt @ Model("PBE-alpha2", MU_PBE, .25).increment(p)
    vals["RPBE"] = wt @ (-.804*np.expm1(-MU_PBE*p/.804))
    return vals


def run(solution):
    raw, table, slope = [], [], []
    fock = {int(r["Z"]): r for r in read_csv("extended_exchange.csv")}
    for z in CHARGES:
        ds, occ, _ = meshes(solution, z)
        assert rank(occ) == int(fock[z]["rank"])
        values = [evaluate(solution, z, h, occ) for h in ds]
        for model in values[0]:
            a, b, c = [r[model] for r in values]
            for h, v in zip(ds, (a, b, c), strict=True):
                raw.append(dict(Z=z, rank=rank(occ), ds=h, model=model,
                                **dict(zip(LABELS, v, strict=True))))
            last = (4*c-b)/3
            y = (64*c-20*b+a)/45
            table.append(dict(Z=z, rank=rank(occ), model=model, **dict(zip(LABELS, y, strict=True)),
                              outside=sum(y[1:]), total=sum(y), C=sum(y)/log(z),
                              C_Fock=fock[z]["C"], deviation=sum(y)/log(z)-float(fock[z]["C"]),
                              last_change=sum(y-last)))
        print(z, rank(occ), "done", flush=True)
    for model in values[0]:
        for low in CHARGES[:4]:
            sub = [r for r in table if r["model"] == model and r["Z"] >= low]
            x = np.log([r["Z"] for r in sub])
            for region in ("core", "outside", "total"):
                y = np.array([r[region] for r in sub])
                a, b = np.polyfit(x, y, 1)
                slope.append(dict(model=model, region=region, first_Z=low, last_Z=CHARGES[-1],
                                  n=len(x), slope=a, intercept=b, rms=np.sqrt(np.mean((y-a*x-b)**2))))
    save("high_density_meshes.csv", raw)
    save("high_density.csv", table)
    save("high_density_slopes.csv", slope)


if __name__ == "__main__":
    with threadpool_limits(1):
        run(screen()[0])
