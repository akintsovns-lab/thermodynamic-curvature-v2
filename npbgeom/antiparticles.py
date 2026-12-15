"""Particle-antiparticle pairs and charged/neutral mixtures (Sec. 4.4).

phi_pm(beta, gamma) = phi(beta, gamma) + phi(beta, -gamma).  Physical-unit
mixtures (nucleon-antinucleon + neutral pions) are assembled from reduced
derivative tables: for a species of degeneracy g and mass m at temperature T,
    d^{i+j} phi / d beta^i d gamma^j = g/(2 pi^2) T^{3+i} phi_hat_{ij}(m/T).
"""
from __future__ import annotations

import mpmath as mp

from .curvature import R_hat
from .metric_curvature import det_metric, ricci_scalar_hessian
from .moments import phi_derivatives, with_antiparticles
from .occupations import Statistics

HBARC = 197.3269804  # MeV fm (CODATA 2018)


def R_MJ_pm_closed(zeta, mu_over_T):
    """Eq. (R-MJpm) in reduced form (g_s = 1 measure, T = 1): returns R_hat."""
    z = mp.mpf(zeta)
    # Boltzmann moments M_n = int p^2 eps^n e^{-eps} dp
    M = [mp.quad(lambda p: p ** 2 * mp.sqrt(p * p + z * z) ** n * mp.exp(-mp.sqrt(p * p + z * z)),
                 [0, 1, 10, mp.inf]) for n in range(4)]
    e1, e2, e3 = M[1] / M[0], M[2] / M[0], M[3] / M[0]
    s = mp.tanh(mu_over_T)
    rho = 2 * mp.cosh(mu_over_T) * M[0]
    return -(1 - s ** 2) * e1 * (e3 - e1 * e2) / (2 * rho * (e2 - s ** 2 * e1 ** 2) ** 2)


def R_hat_pair(stat, zeta, mu_over_T, **kw):
    """Reduced curvature of the pair at chemical potential mu (alpha = zeta - mu/T)."""
    return R_hat(stat, zeta, zeta - mu_over_T, pair=True, method="A", **kw)


def RP_over_T_pair(stat, zeta, mu_over_T=0.0, back="ld"):
    """R P / T for the pair (dimensionless; independent of g_s)."""
    d = with_antiparticles(stat, zeta, zeta - mu_over_T, order=3, back=back)
    R = ricci_scalar_hessian(d)
    # P/T = phi (per unit volume); with the same reduced measure R_hat * phi_hat
    return R * d[(0, 0)]


def massless_pair_values():
    """Reduced values -45/(7 pi^4) (FD), -1/16 (MJ), -45/(8 pi^4) (BE)."""
    return {"FD": -45 / (7 * mp.pi ** 4), "MJ": -mp.mpf(1) / 16, "BE": -45 / (8 * mp.pi ** 4)}


def physical_table(stat, g, m_MeV, T_MeV, mu_MeV=0.0, pair=True, back="ld"):
    """Derivative table of phi in physical units (MeV powers) for one species."""
    zeta = m_MeV / T_MeV
    alpha = (m_MeV - mu_MeV) / T_MeV
    if pair:
        d = with_antiparticles(stat, zeta, alpha, order=3, back=back)
    else:
        d = phi_derivatives(stat, zeta, alpha, order=3, back=back)
    pref = g / (2 * mp.pi ** 2)
    return {k: pref * mp.mpf(T_MeV) ** (3 + k[0]) * mp.mpf(str(v)) for k, v in d.items()}


def neutral_table(stat, g, m_MeV, T_MeV, mu_MeV=0.0, back="ld"):
    """A species neutral under the conserved charge: phi depends on beta only."""
    d = physical_table(stat, g, m_MeV, T_MeV, mu_MeV, pair=False, back=back)
    return {k: (v if k[1] == 0 else mp.mpf(0)) for k, v in d.items()}


def R_fm3(table):
    """Curvature in fm^3 from a physical-unit derivative table (MeV^3 -> fm^3)."""
    R = ricci_scalar_hessian(table)      # MeV^-3
    return R * HBARC ** 3


def add_tables(*ts):
    return {k: sum(t[k] for t in ts) for k in ts[0]}


def mu_star(zeta, tol=1e-12):
    """mu*/m above which the Bose pair has R > 0 (bisection in alpha = (m - mu)/T)."""
    BE = Statistics("bg", -1)
    f = lambda al: float(R_hat_pair_alpha(BE, zeta, al))
    lo, hi = 1e-10, float(zeta)          # alpha range: mu from ~m down to 0
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return None
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if flo * fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
        if hi - lo < tol * max(1.0, hi):
            break
    alpha = 0.5 * (lo + hi)
    return 1 - alpha / zeta


def pair_table_alpha(stat, zeta, alpha, back="ld", dps=30):
    """Pair derivative table in the affine coordinates (beta, alpha) of the particle.

    The antiparticle has alpha' = 2 beta m - alpha, so in (beta, alpha)
    d_beta = d_beta' + 2m d_alpha',  d_alpha = -d_alpha'.  Its table is computed in
    its own coordinates (no infrared enhancement there) and transformed with the
    chain rule; the particle table is computed directly in (beta, alpha).  This
    avoids the cancellation of the large infrared terms as alpha -> 0.
    """
    from math import comb
    d_p = phi_derivatives(stat, zeta, alpha, order=3, back=back, dps=dps, coords="alpha")
    d_a = phi_derivatives(stat, zeta, 2 * zeta - alpha, order=3, back=back, dps=dps,
                          coords="alpha")
    out = {}
    for (i, j), v in d_p.items():
        acc = 0
        for k in range(i + 1):
            key = (i - k, j + k)
            if key in d_a:
                acc = acc + comb(i, k) * (2 * zeta) ** k * (-1) ** j * d_a[key]
        out[(i, j)] = v + acc
    return out


def R_hat_pair_alpha(stat, zeta, alpha, **kw):
    return ricci_scalar_hessian(pair_table_alpha(stat, zeta, alpha, **kw))
