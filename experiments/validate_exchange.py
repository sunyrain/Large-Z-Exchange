"""Independent constraints, derivative tests and end-to-end PySCF checks."""
import argparse
from math import exp, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from pyscf import dft, lib
from exchange import (CX, KAPPA, MODELS, LZ17_H, PBESOL, PBE,
                      configure)
from orbital import ORBITAL as TAU_MODELS, LZ17_TAU, configure_orbital
from response import LZ17_R, shape
from systems import molecule
from benchmark import save

ORBITAL = TAU_MODELS+(LZ17_R,)


def single(mu, b, gaussian=False):
    """Independent radial formula, no use of the grid evaluator or density cutoff."""
    def radial(r):
        if gaussian:
            n = exp(-r*r)/pi**1.5
            log_gradient = r
        else:
            n = exp(-2*r)/pi
            log_gradient = 1.
        p = log_gradient**2/(6*pi*pi*n)**(2/3)
        t = mu*p/KAPPA
        f = 1 + KAPPA*(1 - 1/(1 + t + b*t*t))
        return 2*pi*CX*r**2*(2*n)**(4/3)*f
    return quad(radial, 0., 12. if gaussian else 32., epsabs=1.e-13, epsrel=1.e-13)[0]


def hydrogen():
    rows = []
    for model in MODELS:
        if model.b:
            fitted = brentq(lambda b: single(model.mu, b)-5/16, 0., 16., xtol=1.e-13)
            assert abs(fitted - model.b) < 3.e-12
        h = single(model.mu, model.b)
        g = single(model.mu, model.b, True)
        # The exchange of an isolated alpha electron is exactly minus its Hartree energy.
        rows.append(dict(model=model.name, mu=model.mu, b=model.b, H_exchange=-h,
                         H_error=5/16-h, gaussian_exchange=-g,
                         gaussian_error=1/sqrt(2*pi)-g))
    # Independent quadrature of the full spin-resolved energy on the exponential density.
    r = np.linspace(0., 30., 60001)
    n = np.exp(-2*r)/pi
    rho = np.zeros((2, 5, len(r)))
    rho[0, 0], rho[0, 1], rho[0, 4] = n, -2*n, n/2
    for model in (*MODELS, *ORBITAL):
        fields = rho if model in ORBITAL else rho[:, :4]
        value = np.trapz(4*pi*r*r*model.grid(fields, 1)[0], r)
        plain = model.calibrated if model in ORBITAL else model
        assert abs(value+single(plain.mu, plain.b)) < 1.e-10
    return rows


def grid_tests():
    rng = np.random.default_rng(158)
    p = np.r_[0., np.geomspace(1.e-13, 1.e+30, 600)]
    h,d = shape(p)
    assert h.min()>=0 and h.max()<=16/27+1.e-14
    assert shape(0.)==(0.,0.) and shape(1.)==(0.,0.)
    assert abs(LZ17_R.coefficient-7/180)<1.e-15
    assert abs(1+4.5*LZ17_R.base.mu-50*LZ17_R.coefficient)<1.e-14
    sample = rng.uniform(.01, 1.5, (2, 5, 200))
    sample[:, 0] += .4
    sample[:, 4] += np.sum(sample[:, 1:4]**2, axis=1)/(8*sample[:, 0])
    rows = []
    for m in MODELS:
        f, df = m.enhancement(p)
        assert f[0] == 1 and df[0] == m.mu and df.min() >= 0
        assert min(f) >= 1 and max(f) <= 1+KAPPA+1.e-15 and min(np.diff(f)) >= -1.e-15
        assert np.max(abs((f-1)-m.increment(p))) < 1.e-15
    for model in (*MODELS, *ORBITAL):
        count = 5 if model in ORBITAL else 4
        rho = sample[:, :count]
        ex, vn, vs, *vt = model.grid(rho, 1)
        # Invariance under spin interchange and the exact uniform coordinate scaling law.
        np.testing.assert_allclose(model.grid(rho[::-1], 1)[0], ex, atol=1.e-13, rtol=1.e-13)
        equal = np.stack([rho[0]/2, rho[0]/2])
        np.testing.assert_allclose(model.grid(equal, 1)[0], model.grid(rho[0])[0], atol=1.e-13)
        scale = 2.3
        mult = scale**np.array([3, 4, 4, 4, 5][:count])
        scaled = model.grid(rho*mult[None, :, None], 1)[0]
        np.testing.assert_allclose(scaled, ex*scale**4, atol=1.e-12, rtol=1.e-13)
        for field in model.grid(np.zeros_like(rho), 1):
            assert np.all(np.isfinite(field)) and np.max(abs(field)) == 0.
        # Derivatives in both spin channels including the chain rule for sigma and tau.
        numerical = []
        for s in range(2):
            for k in range(count):
                h = 3.e-5
                def shift(multiple):
                    x = rho.copy()
                    x[s, k] += multiple*h
                    return model.grid(x, 1)[0]
                deriv = (shift(-2)-8*shift(-1)+8*shift(1)-shift(2))/(12*h)
                actual = vn[:,s] if k == 0 else (
                    vt[0][:,s] if k == 4 else 2*rho[s,k]*vs[:,2*s])
                numerical.append(np.max(abs(deriv-actual)))
        assert max(numerical) < 4.e-9, (model, numerical)
        rows.append(dict(model=model.name, max_derivative_error=max(numerical)))
    for spin in (0, 1):
        fields = sample[:, :4] if spin else sample[0, :4]
        for m, code in [(PBE, "GGA_X_PBE"), (PBESOL, "GGA_X_PBE_SOL")]:
            ref, ref_v, _, _ = dft.libxc.eval_xc(code+",GGA_C_PBE", fields, spin=spin, deriv=1)
            exc, v, _, _ = m.callback("GGA_C_PBE")("", fields, spin=spin, deriv=1)
            for got, want in zip([exc, *v[:2]], [ref, *ref_v[:2]], strict=True):
                np.testing.assert_allclose(got, want, rtol=1.e-11, atol=1.e-12)
    return rows


def matrix_tests():
    """Compare PySCF's assembled potential to a directional energy derivative."""
    rng = np.random.default_rng(609)
    biggest = 0.
    for name in ("H2", "Li"):
        mol = molecule(name)
        grids = dft.gen_grid.Grids(mol)
        grids.level = 2
        grids.build()
        a = rng.normal(size=(2, mol.nao, mol.nao))
        a = a@a.transpose(0, 2, 1)/mol.nao + np.eye(mol.nao)
        dm = a if mol.spin else a[0]
        direction = rng.normal(size=dm.shape)/mol.nao
        direction = direction + np.swapaxes(direction, -1, -2)
        for model in (LZ17_H, LZ17_TAU, LZ17_R, PBE):
            mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
            (configure_orbital if model in ORBITAL else configure)(mf, model)
            ni = mf._numint
            def calculate(t):
                f = ni.nr_uks if mol.spin else ni.nr_rks
                return f(mol, grids, mf.xc, dm + t*direction, hermi=1)
            _, e, matrix = calculate(0.)
            h = 5.e-5
            numerical = (calculate(h)[1]-calculate(-h)[1])/(2*h)
            analytic = np.sum(matrix*direction)
            error = abs(numerical-analytic)
            assert error < 2.e-7, (name, model, error)
            biggest = max(biggest, error)
            if model == PBE:
                default = dft.numint.NumInt()
                f = default.nr_uks if mol.spin else default.nr_rks
                _, expected, v = f(mol, grids, "PBE,PBE", dm, hermi=1)
                assert abs(e-expected) < 1.e-9 and np.max(abs(matrix-v)) < 1.e-10
    return biggest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Refresh the one-electron table.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    lib.num_threads(2)
    examples = hydrogen()
    rows = grid_tests()
    matrix = matrix_tests()
    if args.write:
        save("one_electron.csv", examples)
    print("Hydrogen calibration, spin scaling, coordinate scaling, bounds and Libxc controls passed.")
    print("Maximum grid partial derivative discrepancy", max(r["max_derivative_error"] for r in rows))
    print("Maximum AO matrix directional derivative discrepancy", matrix)


if __name__ == "__main__":
    main()
