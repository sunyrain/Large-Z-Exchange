"""A response-constrained exchange prototype for real, collinear orbitals.

LZ17-R keeps the LZ17-H small-gradient coefficient and one-orbital energy.
Its Pauli-variable curvature cancels a specific high-frequency local response
in an oscillator. It does not recover general Fock exchange.
"""
from math import pi
import numpy as np
from exchange import CX, REDUCED, VACUUM, LZ17, LZ17_H
from orbital import OrbitalModel

CT = .3*(3*pi*pi)**(2/3)


def shape(alpha):
    """64 alpha^2 (alpha-1)^2/(1+alpha)^6 and its first derivative."""
    w = 1/(1+alpha)
    t = 1-2*w
    u = t*t
    v = 4*(alpha*w)*w
    return 4*u*v*v, 16*v*(v-2*u)*t*w*w


class ResponseModel(OrbitalModel):
    @property
    def coefficient(self):
        return (1+4.5*self.base.mu)/50

    def volume(self, n, sigma, tau):
        """Return energy per volume and first derivatives in unpolarized variables.

        The Pauli ratio is measured relative to the positive kinetic density
        of a uniform gas. Tiny negative residuals at one orbital are clipped.
        """
        n, sigma, tau = np.broadcast_arrays(n,sigma,tau)
        active = n > VACUUM
        density = np.where(active,n,1.)
        root = np.cbrt(density)
        fourth = root**4
        p = REDUCED*sigma/(fourth*fourth)
        kinetic = CT*density*root*root
        U = tau/kinetic
        alpha = np.maximum(0.,(tau-sigma/(8*density))/kinetic)
        h, dh = shape(alpha)
        damping = 1/(1+p)
        coefficient = self.coefficient*damping*damping
        f, fp = self.calibrated.enhancement(p)
        f -= coefficient*h
        fu = -coefficient*dh
        # Differentiate p at fixed U. alpha=U-5p/3.
        fp += 2*coefficient*h*damping - (5/3)*fu
        e = -CX*fourth*f
        vn = -CX*root*((4/3)*f-(8/3)*p*fp-(5/3)*U*fu)
        vs = -CX*REDUCED*fp/fourth
        vt = -CX*fourth*fu/kinetic
        return tuple(np.where(active,x,0.) for x in (e,vn,vs,vt))


LZ17_R = ResponseModel("LZ17-R", LZ17, LZ17_H)
