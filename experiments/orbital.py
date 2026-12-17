"""Exploratory meta-GGA using the von Weizsaecker fraction for real orbitals."""
from dataclasses import dataclass
import numpy as np
from exchange import CX, KAPPA, REDUCED, VACUUM, Model, PBESOL, LZ17, PBE, GE_H, LZ17_H, PBE_H


@dataclass(frozen=True)
class OrbitalModel:
    name: str
    base: Model
    calibrated: Model

    def __post_init__(self):
        if self.base.mu != self.calibrated.mu or self.base.b or not self.calibrated.b:
            raise ValueError("Require an uncalibrated and a calibrated factor of equal slope.")

    def volume(self, n, sigma, tau):
        """e, de/dn, de/dsigma, de/dtau with tau = sum_i |grad psi_i|^2/2.

        On a physical spin channel sigma <= 8*n*tau. Use the interior derivative
        also on the one-orbital boundary. At zero kinetic energy the correction
        and its first derivatives vanish by the quadratic factor in sigma.
        """
        n, sigma, tau = np.broadcast_arrays(n, sigma, tau)
        active = n > VACUUM
        safe_n = np.where(active, n, 1.)
        root = np.cbrt(safe_n)
        fourth = root**4
        p = REDUCED*sigma/(fourth*fourth)
        t = (self.base.mu/KAPPA)*p
        q = 1/(1+t)
        v = t*q
        b = self.calibrated.b
        # F_cal - F_base evaluated without cancellation near p = 0.
        delta = KAPPA*b*q*v*v/(q + b*v*v)
        ok = active & (tau > 0.)
        safe_tau = np.where(ok, tau, 1.)
        z = np.where(ok, np.clip(sigma/(8*safe_n*safe_tau), 0., 1.), 0.)
        f0, df0 = self.base.enhancement(p)
        _, df1 = self.calibrated.enhancement(p)
        f = f0 + z*delta
        df = df0 + z*(df1-df0)
        dz = -CX*fourth*delta
        e = -CX*fourth*f
        vn = -(4/3)*CX*root*(f-2*p*df) - dz*z/safe_n
        vs = -CX*REDUCED*df/fourth + np.where(ok, dz/(8*safe_n*safe_tau), 0.)
        vt = -dz*z/safe_tau
        return tuple(np.where(active, x, 0.) for x in (e, vn, vs, vt))

    def grid(self, rho, spin=0):
        rho = np.asarray(rho)
        if rho.shape[-2] not in (5, 6):
            raise ValueError("Expected density, three derivatives, optional Laplacian, and tau.")
        if spin == 0:
            sigma = np.einsum("in,in->n", rho[1:4], rho[1:4])
            return self.volume(rho[0], sigma, rho[-1])
        if spin != 1 or rho.ndim != 3 or rho.shape[0] != 2:
            raise ValueError("Expected two spin channels.")
        sigma = np.einsum("sin,sin->sn", rho[:, 1:4], rho[:, 1:4])
        e, vn, vs, vt = self.volume(2*rho[:, 0], 4*sigma, 2*rho[:, -1])
        return e.sum(axis=0)/2, vn.T, np.column_stack((2*vs[0], np.zeros_like(vs[0]), 2*vs[1])), vt.T

    def callback(self, correlation=None):
        def eval_xc(xc_code, rho, spin=0, relativity=0, deriv=1, omega=None, verbose=None):
            if deriv not in (0, 1) or relativity or omega not in (None, 0):
                raise NotImplementedError("Only nonrelativistic energies and first derivatives.")
            rho = np.asarray(rho)
            e, vn, vs, vt = self.grid(rho, spin)
            n = rho[:, 0].sum(axis=0) if spin else rho[0]
            exc = np.divide(e, n, out=np.zeros_like(e), where=n > 0)
            if correlation:
                from pyscf.dft import libxc
                eps, vc, _, _ = libxc.eval_xc(correlation, rho[..., :4, :], spin=spin, deriv=deriv)
                exc += eps
                if deriv:
                    vn, vs = vn + vc[0], vs + vc[1]
            return exc, (vn, vs, None, vt) if deriv else None, None, None
        return eval_xc


GE_TAU = OrbitalModel("GE2-tau", PBESOL, GE_H)
PBE_TAU = OrbitalModel("PBE-tau", PBE, PBE_H)
LZ17_TAU = OrbitalModel("LZ17-tau", LZ17, LZ17_H)
ORBITAL = (GE_TAU, PBE_TAU, LZ17_TAU)


def configure_orbital(mf, model, correlation="GGA_C_PBE"):
    """Use an explicit meta-GGA grid and the ordinary nonhybrid SCF path."""
    mf.xc = "MGGA_X_TPSS," + (correlation or "")
    return mf.define_xc_(model.callback(correlation), xctype="MGGA", hyb=0.)
