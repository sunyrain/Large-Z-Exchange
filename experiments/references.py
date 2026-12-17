"""Compare smooth TF quadrature, its asymptotic expansion, and occupied TF orbitals."""
import argparse
import csv
from math import atan, atanh, log, pi, sqrt
import numpy as np
from threadpoolctl import threadpool_limits
from exchange import MODELS, KAPPA, REDUCED
from orbital import ORBITAL
from projector import HERE, CX, orbitals, screen
from summarize import save

A = 9/32


def radial_constant(b):
    """Finite part of the rational shape, in the t = mu*p/kappa variable."""
    if b == 0:
        return 0.
    if b < .25:
        root = sqrt(1-4*b)
        integral = 2*atanh(root)/root
    elif b == .25:
        integral = 2.
    else:
        root = sqrt(4*b-1)
        integral = 2*atan(root)/root
    return -.5*log(b) + (b-.5)*integral


def smooth_case(solution, ds):
    # x = Z^(1/3) r. Replace the screen by its limiting value below exp(-20).
    s = np.linspace(-60., 18., int(round(78/ds))+1)
    x = np.exp(s)
    y, dy = solution(np.maximum(s, -20.))
    y[s < -20.] = 0.
    dy[s < -20.] = 0.
    chi = np.exp(y)
    weight = chi*(1-dy)**2
    missing = np.abs(np.exp(-60.)/1.e-12)
    assert missing < 1.e-12
    # The cutoff point s = 0 is shared between the two trapezoidal integrals.
    mid = int(round(60/ds))
    c_tf = np.trapz(weight[:mid+1]-1, dx=ds) + np.trapz(weight[mid:], dx=ds)
    table = []
    for model in MODELS[1:]:
        slope = 81*model.mu
        const = 432*A*model.mu*(c_tf + log(KAPPA/(A*model.mu)) + radial_constant(model.b))
        for z in (10, 36, 118, 512, 4096, 32768, 10**6, 10**9, 10**12, 10**15, 10**18):
            eps = z**(-2/3)
            p = A*eps*(1-dy)**2/(x*chi)
            # Compute the increment directly. F - 1 by subtraction loses significant digits.
            raw = 432/eps*np.trapz(x*chi**2*model.increment(p), dx=ds)
            asymptotic = slope*log(z) + const
            table.append(dict(model=model.name, Z=z, C_TF=c_tf, slope=slope, intercept=const,
                              Y=raw, Y_asymptotic=asymptotic, residual=raw-asymptotic,
                              coefficient=raw/log(z)))
    return table


def smooth(solution):
    coarse = smooth_case(solution, .002)
    fine = smooth_case(solution, .001)
    for a, b in zip(coarse, fine, strict=True):
        b["mesh_difference"] = abs(b["Y"]-a["Y"])
        assert b["mesh_difference"] < 1.e-5
        if b["Z"] == 10**18:
            assert abs(b["residual"]) < 5.e-6
            print(b["model"], "TF slope, intercept, residual", b["slope"], b["intercept"],
                  b["residual"], flush=True)
    save("smooth_tf.csv", fine)


def fields(shells, x, ds, *, signed=False):
    """Positive kinetic energy density from radial derivatives and angular momentum."""
    charge = np.zeros_like(x)
    grad = np.zeros_like(x)
    kinetic = np.zeros_like(x)
    for ell, g in enumerate(shells):
        dg = np.gradient(g, ds, axis=1, edge_order=2)
        dg[:, 2:-2] = (8*(g[:, 3:-1] - g[:, 1:-3]) - (g[:, 4:] - g[:, :-4]))/(12*ds)
        dg -= 1.5*g
        d = 2*(2*ell+1)
        charge += d*np.sum(g*g, axis=0)
        grad += 2*d*np.sum(g*dg, axis=0)
        kinetic += .5*d*np.sum(dg*dg + ell*(ell+1)*g*g, axis=0)
    volume = 4*pi*ds*x**3
    n = charge/volume
    sigma = (grad/(x*volume))**2
    tau = kinetic/(x*x*volume)
    assert np.min((8*n*tau - sigma)/(1.+sigma)) > -1.e-12
    use = n > 1.e-25
    n, sigma, tau = n[use], sigma[use], tau[use]
    p = REDUCED*sigma/n**(8/3)
    iso = np.divide(sigma, 8*n*tau, out=np.zeros_like(sigma), where=tau > 0.)
    assert iso.max() < 1.000001
    if signed:
        return n, volume[use], p, iso, grad[use]/volume[use]
    return n, volume[use], p, iso


def read_csv(filename):
    with (HERE/filename).open(encoding="utf-8") as fp:
        return list(csv.DictReader(fp))


def projected(solution):
    meshes = read_csv("meshes.csv") + read_csv("large_meshes.csv")
    stored = read_csv("summary.csv")
    table = []
    for entry in stored:
        z = int(entry["Z"])
        factor = z**(1/3)
        results = []
        for ds in (.0025, .00125):
            s = np.linspace(-18., 10., int(round(28/ds))+1)[1:-1]
            x = np.exp(s)
            shells, _, err = orbitals(z, x, np.exp(solution(s)[0]), ds)
            rank = sum(2*(2*l+1)*len(g) for l, g in enumerate(shells))
            assert rank == int(entry["rank"])
            n, vol, p, iso = fields(shells, x, ds)
            assert abs(n@vol-rank) < 1.e-7
            weight = CX*factor*n**(4/3)*vol
            raw = next(r for r in meshes if int(r["Z"]) == z and float(r["ds"]) == ds
                       and float(r["left"]) == -18.)
            assert abs(weight.sum()/float(raw["L"])-1) < 1.e-10
            normalizer = 108*pi*pi/(z*log(z))
            coeff = {m.name: normalizer*(weight @ m.increment(p)) for m in MODELS}
            for m in ORBITAL:
                correction = (1-iso)*m.base.increment(p) + iso*m.calibrated.increment(p)
                coeff[m.name] = normalizer*(weight @ correction)
            results.append(coeff)
        fock = float(entry["C_extrapolated"])
        for name, val in results[1].items():
            extrapolated = (4*val-results[0][name])/3
            table.append(dict(Z=z, rank=rank, model=name, C_fock=fock, C_model=extrapolated,
                              C_model_fine=val, error=extrapolated-fock,
                              fine_mesh_change=abs(val-results[0][name])))
        print(z, rank, round(fock, 4), round(results[1]["LZ17-H"], 4), flush=True)
    save("projected_tf.csv", table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smooth-only", action="store_true")
    with threadpool_limits(1):
        sol, _ = screen()
        smooth(sol)
        if not parser.parse_args().smooth_only:
            projected(sol)
