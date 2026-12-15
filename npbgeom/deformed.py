"""Tsallis and Kaniadakis gases (Sec. 5): closed forms and numerical checks.

All curvatures here are R^chi (susceptibility metric); see metric_curvature.
"""
from __future__ import annotations

import mpmath as mp

from .curvature import R_hat
from .moments import phi_derivatives
from .metric_curvature import ricci_scalar_hessian
from .occupations import Statistics
from . import virial


# ------------------------------------------------------------- Tsallis
def C_q(q):
    """C(q) of Eq. (Rq-dilute), tau = 1/(q-1)."""
    t = 1 / (mp.mpf(q) - 1)
    return (t - 1) ** 2 * (t - 2) * (t - 3) ** 2 * (t - 4) / (4 * (2 * t - 1) * (2 * t - 3))


def C_escort(q):
    """C_e(q) of Eq. (Rq-escort)."""
    t = 1 / (mp.mpf(q) - 1)
    return t * (t - 1) ** 2 * (t - 2) ** 2 * (t - 3) / (4 * (t + 1) * (2 * t - 1) * (2 * t - 3))


def massless_plateau(q, escort=False):
    t = 1 / (mp.mpf(q) - 1)
    return C_escort(q) / t ** 3 if escort else C_q(q) / t ** 4


def tsallis_dilute_check(q, gamma, a=1, zeta=0.0, escort=False, back="ld", dps=40):
    """-a * R_hat * gbar^4 (or gbar^3 for escort) at large gamma, to compare with C(q) (C_e(q)).

    The sign factor -a makes the quantity positive for both branches; the manuscript checks
    use the default a=+1 (FD branch)."""
    kind = "escort" if escort else "tsallis"
    st = Statistics(kind, a, q=q)
    gbar = mp.mpf(gamma) + 1 / (mp.mpf(q) - 1)
    R = R_hat(st, zeta, gamma + zeta, back=back, dps=dps)
    return mp.mpf(str(R)) * gbar ** (3 if escort else 4) * (-a)


# ------------------------------------------------------------- Kaniadakis
def R_kappa_leading(kappa, zeta, alpha):
    """Leading-order classical Kaniadakis curvature, Eq. (Rkappa), reduced units.

    R_hat = -kappa^2 Upsilon(zeta)/rho_hat, rho_hat = z A1_hat with
    A1_hat = int p^2 e^{-eps} dp = zeta^2 K2(zeta) and z A1 = zt e^{zeta} A1.
    """
    z = mp.mpf(zeta)
    A1 = z ** 2 * mp.besselk(2, z) if z > 0 else mp.mpf(2)
    rho = mp.exp(-mp.mpf(alpha) + z) * A1
    return -mp.mpf(kappa) ** 2 * virial.Upsilon(zeta) / rho


def K_kappa(kappa):
    """K(kappa) of Eq. (Rkappa-dilute)."""
    t = 1 / mp.mpf(kappa)
    return (2 * mp.mpf(kappa)) ** t * (t - 1) * (t - 2) * (t - 3) ** 2 * (t - 4) / (t + 1)


def kaniadakis_dilute_check(kappa, gamma, zeta=0.0, back="mp", dps=40):
    """R_hat / [-K gamma^{1/kappa - 6}] at large gamma (classical branch)."""
    st = Statistics("kaniadakis", 0, kappa=kappa)
    R = R_hat(st, zeta, gamma + zeta, back=back, dps=dps)
    return mp.mpf(str(R)) / (-K_kappa(kappa) * mp.mpf(gamma) ** (1 / mp.mpf(kappa) - 6))


def zt_star(kappa, zeta, lo=1e-8, hi=None, back="ld"):
    """Sign-inversion activity of the kappa-Bose gas (Table 2), by bisection in ln zt."""
    st = Statistics("kaniadakis", -1, kappa=kappa)
    f = lambda lnzt: float(R_hat(st, zeta, -lnzt, back=back, method="A"))
    a, b = mp.log(lo), mp.log(1 - 1e-9) if hi is None else mp.log(hi)
    fa, fb = f(float(a)), f(float(b))
    if fa * fb > 0:
        return None
    a, b = float(a), float(b)
    for _ in range(80):
        c = 0.5 * (a + b)
        fc = f(c)
        if fa * fc <= 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
        if abs(b - a) < 1e-13:
            break
    return mp.exp(0.5 * (a + b))


def count_sign_changes(stat, zeta, lnzt_grid, back="ld"):
    vals = [float(R_hat(stat, zeta, -x, back=back, method="A")) for x in lnzt_grid]
    ch = sum(1 for u, v in zip(vals, vals[1:]) if u * v < 0)
    return ch, vals


def crossover_ratio(zeta):
    """Upsilon/(2 Xi) of Eq. (35) (crossover).

    At leading order in kappa the crossover is rho_* |B2| = kappa^2 Upsilon/(2 Xi), where
    rho_* = rho_0(beta, gamma_*) = z A1 is the Maxwell-Juettner reference density at the
    crossover (not the density of the deformed gas, which differs at O(kappa^2))."""
    return virial.Upsilon(zeta) / (2 * virial.Xi(zeta))
