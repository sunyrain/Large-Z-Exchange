"""Bounded GGA exchange family, its energy derivatives and a PySCF callback.

All arguments use Hartree atomic units. The functions operate on NumPy arrays.
A spin-unpolarized density is the total density, never a single-spin density.
No PySCF import is required for the exchange model itself.
"""
from dataclasses import dataclass
from math import pi
import numpy as np

KAPPA = 0.804
CX = 0.75*(3/pi)**(1/3)
REDUCED = 1/(4*(3*pi*pi)**(2/3))
MU_GE = 10/81
MU_LZ = 17/81
MU_PBE = 0.2195149727645171
# The density cutoff is a numerical convention confined to the grid evaluator.
VACUUM = 1.e-24


@dataclass(frozen=True)
class Model:
    name: str
    mu: float
    b: float = 0.

    def __post_init__(self):
        if min(self.mu, self.b) < 0 or not np.isfinite([self.mu, self.b]).all():
            raise ValueError("Expected finite nonnegative slope and curvature parameters.")

    def increment(self, p):
        """F - 1, evaluated without subtracting two numbers close to one."""
        t = (self.mu/KAPPA)*np.asarray(p, dtype=float)
        q = 1/(1+t)
        v = t*q
        if not self.b:
            return KAPPA*v
        return KAPPA*v*(q + self.b*v)/(q + self.b*v*v)

    def enhancement(self, p):
        """F and dF/dp, where p is the square of the reduced gradient."""
        t = (self.mu/KAPPA)*np.asarray(p, dtype=float)
        q = 1/(1+t)
        v = t*q
        if not self.b:
            return 1 + KAPPA*v, self.mu*q*q
        den = q + self.b*v*v
        value = 1 + KAPPA*v*(q + self.b*v)/den
        slope = self.mu*q**3*(q + 2*self.b*v)/den**2
        return value, slope

    def volume(self, n, sigma):
        """Return e(n, sigma), de/dn and de/dsigma with sigma = |grad n|^2."""
        n, sigma = np.broadcast_arrays(np.asarray(n, float), np.asarray(sigma, float))
        active = n > VACUUM
        root = np.cbrt(np.where(active, n, 1.))
        fourth = root**4
        p = REDUCED*sigma/(fourth*fourth)
        f, df = self.enhancement(p)
        e = -CX*fourth*f
        vn = -(4/3)*CX*root*(f - 2*p*df)
        vs = -CX*REDUCED*df/fourth
        return tuple(np.where(active, x, 0.) for x in (e, vn, vs))

    def grid(self, rho, spin=0):
        """Return the exchange per volume and the two first Libxc derivative arrays."""
        rho = np.asarray(rho)
        if spin == 0:
            if rho.ndim != 2 or rho.shape[0] != 4:
                raise ValueError("Expected an unpolarized GGA density of shape (4,N).")
            sigma = np.einsum("in,in->n", rho[1:4], rho[1:4])
            return self.volume(rho[0], sigma)
        if spin != 1 or rho.ndim != 3 or rho.shape[:2] != (2, 4):
            raise ValueError("Expected a spin-polarized GGA density of shape (2,4,N).")
        sigma = np.einsum("sin,sin->sn", rho[:, 1:4], rho[:, 1:4])
        e, vn, vs = self.volume(2*rho[:, 0], 4*sigma)
        # The cross-gradient entry sigma_ab is absent in exact exchange spin scaling.
        return e.sum(axis=0)/2, vn.T, np.column_stack((2*vs[0], np.zeros_like(vs[0]), 2*vs[1]))

    def callback(self, correlation=None):
        """Return a first-derivative PySCF GGA evaluator, optionally with Libxc correlation."""
        def eval_xc(xc_code, rho, spin=0, relativity=0, deriv=1, omega=None, verbose=None):
            if deriv not in (0, 1) or relativity or omega not in (None, 0):
                raise NotImplementedError("Only nonrelativistic GGA energies and first derivatives.")
            rho = np.asarray(rho)
            e, vn, vs = self.grid(rho, spin)
            n = rho[:, 0].sum(axis=0) if spin else rho[0]
            exc = np.divide(e, n, out=np.zeros_like(e), where=n > 0)
            if correlation:
                from pyscf.dft import libxc
                eps, vc, _, _ = libxc.eval_xc(correlation, rho, spin=spin, deriv=deriv)
                exc = exc + eps
                if deriv:
                    vn, vs = vn + vc[0], vs + vc[1]
            vxc = (vn, vs, None, None) if deriv else None
            return exc, vxc, None, None
        return eval_xc


# b is determined once by the 1s exchange integral in validate_exchange.py.
LDA = Model("LDA", 0.)
PBESOL = Model("PBEsol", MU_GE)
PBE = Model("PBE", MU_PBE)
LZ17 = Model("LZ17", MU_LZ)
GE_H = Model("GE2-H", MU_GE, 7.942474003567571)
PBE_H = Model("PBE-H", MU_PBE, 0.8204255700121111)
LZ17_H = Model("LZ17-H", MU_LZ, 1.0683924620261427)
MODELS = (LDA, PBESOL, PBE, LZ17, GE_H, PBE_H, LZ17_H)
BY_NAME = {x.name: x for x in MODELS}


def configure(mf, model, correlation="GGA_C_PBE"):
    """Attach to a PySCF RKS or UKS object before calling kernel()."""
    mf.xc = "GGA_X_PBE," + (correlation or "")
    return mf.define_xc_(model.callback(correlation), xctype="GGA", hyb=0.)
