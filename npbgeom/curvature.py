"""Front end: reduced curvature R_hat(zeta, alpha) for one species or a pair.

R_hat is defined by Eq. (Rhat): R = 2 pi^2/(g_s T^3) R_hat; for the deformed
occupations it is the curvature R^chi of the susceptibility metric, for BG
statistics the Fisher-Rao/Ruppeiner curvature R^FR.
"""
from __future__ import annotations

import mpmath as mp

from .metric_curvature import (ricci_scalar_cancellation_free, ricci_scalar_christoffel,
                               ricci_scalar_hessian)
from .moments import phi_derivatives, with_antiparticles


def R_hat(stat, zeta, alpha, method="auto", back="ld", dps=30, h=None, pair=False,
          coords=None):
    """Reduced curvature.

    method: 'A'  plain determinant, Eq. (R)
            'B'  Christoffel/Ricci from derivatives up to 4th order
            'cf' cancellation-free determinant (BG and bare Tsallis, single species)
            'auto' -> 'cf' when available for a quantum single-species gas, else 'A'
    """
    if coords is None:
        # affine coordinates (beta, alpha) avoid the cancellation of the large
        # infrared terms near condensation; the pair needs (beta, gamma)
        coords = "gamma" if pair else "alpha"
    kw = dict(back=back, dps=dps, h=h)
    if method == "auto":
        # the cancellation-free row is used only in the non-degenerate regime
        # zt < 1 (alpha > 0); for degenerate Fermi gases the classical reference
        # e^{-y} is not small and the plain determinant is accurate
        method = ("cf" if (not pair and stat.a != 0 and stat.kind in ("bg", "tsallis") and alpha > 0)
                  else "A")
    ctx = mp.workdps(dps) if back == "mp" else _null()
    with ctx:
        if pair:
            d = with_antiparticles(stat, zeta, alpha, order=4 if method == "B" else 3, **kw)
        else:
            d = phi_derivatives(stat, zeta, alpha, order=4 if method == "B" else 3,
                                coords=coords, **kw)
        if method == "A":
            return ricci_scalar_hessian(d)
        if method == "B":
            return ricci_scalar_christoffel(d)
        if method == "cf":
            dd = phi_derivatives(stat, zeta, alpha, order=3, part="delta", coords=coords, **kw)
            return ricci_scalar_cancellation_free(stat, d, dd, alpha - zeta, zeta=zeta,
                                                  coords=coords, alpha=alpha)
    raise ValueError(method)


class _null:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False
