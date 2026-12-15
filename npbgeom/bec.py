"""Curvature near relativistic Bose-Einstein condensation (Sec. 4.3, Appendix A.2).

alpha = (m - mu)/T -> 0.  Normal phase only (continuous density of states), plus
an optional ground-state term for a finite volume V, which regularises the
divergence (illustration of the statement in Sec. 4.3; not used for any number
in the manuscript).
"""
from __future__ import annotations

import mpmath as mp
import numpy as np

from .curvature import R_hat
from .metric_curvature import ricci_scalar_hessian
from .moments import phi_derivatives
from .occupations import Statistics

BE = Statistics("bg", -1)


def Gamma_B(zeta, back="mp", dps=30):
    """Amplitude Gamma_B(zeta) of Eq. (GammaB), evaluated at zt = 1 (alpha = 0)."""
    with mp.workdps(dps):
        d = phi_derivatives(BE, zeta, 0.0, order=3, back=back, dps=dps, coords="alpha", check=False)
        num = d[(2, 0)] * d[(2, 1)] - d[(1, 1)] * d[(3, 0)]
        return num / (mp.pi * (2 * mp.mpf(zeta)) ** mp.mpf(1.5) * d[(2, 0)] ** 2)


def Gamma_B_limits():
    """Small- and large-zeta limits of Gamma_B zeta^{3/2} (Appendix A.2)."""
    small = 90 * mp.zeta(3) / (2 ** 3.5 * mp.pi ** 5)
    large = mp.zeta(1.5) / (5 * mp.sqrt(2) * mp.pi * mp.zeta(2.5))
    return small, large


def NR_coefficient():
    """zeta_R(3/2)/(10 sqrt(pi) zeta_R(5/2)), coefficient of lambda^3/g_s alpha^{-1/2}."""
    return mp.zeta(1.5) / (10 * mp.sqrt(mp.pi) * mp.zeta(2.5))


def massless_log_coefficient():
    """Coefficient of ln[1/(1-z)] in Eq. (RBE-massless)."""
    L2, L3, L4 = mp.zeta(2), mp.zeta(3), mp.zeta(4)
    return L4 * L3 / (4 * L4 * L2 - 3 * L3 ** 2) ** 2


def local_exponent(zeta, a1, a2, **kw):
    """-d ln R_hat / d ln alpha between alpha = a1 and a2."""
    R1 = R_hat(BE, zeta, a1, **kw)
    R2 = R_hat(BE, zeta, a2, **kw)
    return -(mp.log(R2) - mp.log(R1)) / (mp.log(a2) - mp.log(a1))


def validity_threshold(zeta, tol=0.10, amin=1e-14, amax=1.0, n=300):
    """Largest alpha below which the law (RBE) holds to tol on a log grid.

    Criterion: |Gamma_B alpha^{-1/2} / R_hat - 1| < tol (relative error of the law
    with respect to the exact curvature).  With this definition the thresholds
    quoted in Sec. 4.3 (alpha ~ 1e-2 at zeta = 1, i.e. m - mu ~ 1.4 MeV for the
    pion gas at T = 138 MeV, and alpha ~ 5e-6 at zeta = 0.1) are reproduced.
    """
    G = float(Gamma_B(zeta))
    al = np.logspace(np.log10(amin), np.log10(amax), n)
    ok = np.array([abs(G * a ** -0.5 / float(R_hat(BE, zeta, a)) - 1) < tol for a in al])
    if not ok[0]:
        return None
    # first failure
    idx = np.argmin(ok) if not ok.all() else len(ok)
    return al[idx - 1]


def R_hat_with_ground_state(zeta, alpha, V_hat, back="ld"):
    """R_hat including a ground-state term for a finite reduced volume V_hat = V T^3.

    The ground-state contribution to ln Z / V (in reduced units, divided by the
    measure factor g_s/(2 pi^2) like the rest of phi_hat) is
        phi_0 = -(2 pi^2/(g_s V_hat)) * g_s ln(1 - e^{-(beta m + gamma)}) / g_s
    which we take with g_s = 1: phi_0 = -(2 pi^2 / V_hat) ln(1 - e^{-x}),
    x = beta m + gamma = alpha (at beta = 1).  Its derivatives with respect to
    (beta, gamma) bring powers of m.
    """
    d = phi_derivatives(BE, zeta, alpha, order=3, back=back)
    c = 2 * mp.pi ** 2 / V_hat
    x = mp.mpf(alpha)
    # f(x) = -ln(1 - e^{-x}); f^(k) for k = 1..3
    e = mp.exp(-x)
    f1 = -e / (1 - e)
    f2 = e / (1 - e) ** 2
    f3 = -e * (1 + e) / (1 - e) ** 3
    fk = {1: f1, 2: f2, 3: f3}
    m = mp.mpf(zeta)
    out = {}
    for (i, j), val in d.items():
        k = i + j
        add = c * m ** i * fk[k] if k >= 1 else 0
        out[(i, j)] = mp.mpf(float(val)) + add
    return ricci_scalar_hessian(out)
