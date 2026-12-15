"""Moments: derivatives of the Massieu potential by double-exponential quadrature.

Reduced units T = 1 (beta = 1 at the evaluation point), mass zeta = m/T.  The
reduced potential is

    phi_hat(beta, gamma) = int_0^inf dp p^{D-1} F(beta*eps_p + gamma),     F' = -n,

i.e. Eq. (phi) without the factor g_s/(2 pi^2); then R = (2 pi^2/(g_s T^3)) R_hat
(Eq. Rhat) and R_hat is the curvature of phi_hat.  Derivatives:

    phi_{beta^i gamma^j} = - int dp p^{D-1} eps^i n^{(i+j-1)}(y),   i + j >= 1,
    phi_hat              = (beta/D) int dp p^{D+1} n(y)/eps          (pressure form).

Quadrature: momentum axis split at breakpoints (Fermi momentum for degenerate
Fermi gases, the infrared scale (2 zeta alpha)^{1/2} near Bose condensation,
the deformation scale for power-law tails); tanh-sinh on finite segments and
exp-sinh on the last, semi-infinite one.  No momentum cutoff is imposed: the
t-range is chosen such that the neglected end contributions are below the
working precision for the slowest tail allowed by domain_checks.

Back ends
  * 'ld' : numpy long double (80-bit on x86-64, ~19 significant digits, exponent
           range 1e+-4932, so that power-law tails out to p ~ e^1000 and
           activities down to e^-1000 do not overflow or underflow);
  * 'mp' : mpmath at a chosen number of decimal digits.

The state is given by (zeta, alpha) with alpha = (m - mu)/T = gamma + zeta,
y = beta*(eps - m) + (gamma + beta*m); the kinetic energy eps - m is computed as
p^2/(eps + m) to avoid cancellation as alpha -> 0.
"""
from __future__ import annotations

import math
from functools import lru_cache

import mpmath as mp
import numpy as np

from .domain_checks import check_state
from .occupations import Statistics, delta_occupation_derivs, occupation_derivs

LD = np.longdouble

ALL_ORDERS = {2: [(2, 0), (1, 1), (0, 2)],
              3: [(3, 0), (2, 1), (1, 2), (0, 3)],
              4: [(4, 0), (3, 1), (2, 2), (1, 3), (0, 4)]}


# ---------------------------------------------------------------------------
# nodes and weights
# ---------------------------------------------------------------------------
def _ts_nodes(a, b, h, T, back):
    """tanh-sinh nodes/weights on [a, b], endpoints approached without rounding."""
    if back == "ld":
        t = np.arange(-T, T + h / 2, h, dtype=LD)
        u = (LD(math.pi) / 2) * np.sinh(t)
        ch = np.cosh(u)
        half = (LD(b) - LD(a))
        # distances from the nearer endpoint: (b-a) e^{-|u|}/(2 cosh u)
        d = half * np.exp(-np.abs(u)) / (2 * ch)
        x = np.where(u < 0, LD(a) + d, LD(b) - d)
        w = half / 2 * (LD(math.pi) / 2) * np.cosh(t) / ch ** 2 * h
        return x, w
    xs, ws = [], []
    n = int(round(T / h))
    half = mp.mpf(b) - mp.mpf(a)
    for k in range(-n, n + 1):
        t = k * mp.mpf(h)
        u = mp.pi / 2 * mp.sinh(t)
        ch = mp.cosh(u)
        d = half * mp.exp(-abs(u)) / (2 * ch)
        xs.append(mp.mpf(a) + d if u < 0 else mp.mpf(b) - d)
        ws.append(half / 2 * mp.pi / 2 * mp.cosh(t) / ch ** 2 * h)
    return xs, ws


def _es_nodes(a, scale, h, T1, T2, back):
    """exp-sinh nodes on [a, inf): p = a + scale*exp(pi/2 sinh t)."""
    if back == "ld":
        t = np.arange(-T1, T2 + h / 2, h, dtype=LD)
        e = np.exp((LD(math.pi) / 2) * np.sinh(t))
        x = LD(a) + LD(scale) * e
        w = LD(scale) * e * (LD(math.pi) / 2) * np.cosh(t) * h
        return x, w
    xs, ws = [], []
    n1, n2 = int(round(T1 / h)), int(round(T2 / h))
    for k in range(-n1, n2 + 1):
        t = k * mp.mpf(h)
        e = mp.exp(mp.pi / 2 * mp.sinh(t))
        xs.append(mp.mpf(a) + scale * e)
        ws.append(scale * e * mp.pi / 2 * mp.cosh(t) * h)
    return xs, ws


def breakpoints(stat: Statistics, zeta, alpha):
    """Momentum breakpoints for the given state (see module docstring)."""
    bps = set()
    gamma = alpha - zeta
    # degenerate Fermi gas: Fermi momentum where y = 0
    if gamma < -zeta:
        mu = -gamma
        bps.add(math.sqrt(max(mu * mu - zeta * zeta, 0.0)))
    # Bose infrared scale
    if stat.a == -1 and alpha < 1.0:
        pir = math.sqrt(2 * zeta * alpha) if zeta > 0 else alpha
        if pir > 0:
            # the integrand varies on the scale pir and decays as a power above it:
            # one breakpoint per decade between pir and 1 keeps every segment
            # well resolved however small alpha is
            k = 0
            while pir * 10 ** k < 1.0:
                bps.add(pir * 10 ** k)
                k += 1
    # deformation scale (power-law tails) and deep-dilute scale
    tau = stat.tail_exponent
    if tau is not None:
        bps.add(max(1.0, abs(gamma) + (tau if stat.kind != "kaniadakis" else 0.0)))
    if abs(gamma) > 2:
        bps.add(abs(gamma))
    bps.add(1.0)
    bps = sorted(b for b in bps if b > 0)
    # merge breakpoints closer than 1%
    out = []
    for b in bps:
        if not out or b > out[-1] * 1.01:
            out.append(b)
    return out


# Extension of all t-ranges (tanh-sinh and both exp-sinh ends); 0 in production.
# validation/reference_convergence.py sets it > 0 to test the control of the
# neglected end and tail contributions.
T_EXTRA = 0.0


def _nodes(stat, zeta, alpha, h, back, T_ts=None, T_es=(6.0, None)):
    bps = breakpoints(stat, zeta, alpha)
    tau = stat.tail_exponent
    if T_ts is None:
        T_ts = 4.0 if back == "ld" else 5.0
    T1, T2 = T_es
    if T2 is None:
        # exponential tails decay quickly; power tails need a longer exp-sinh range
        T2 = 4.5 if tau is None else 7.2
    T_ts, T1, T2 = T_ts + T_EXTRA, T1 + T_EXTRA, T2 + T_EXTRA
    P, W = [], []
    a = 0.0
    for b in bps:
        x, w = _ts_nodes(a, b, h, T_ts, back)
        P.append(x); W.append(w)
        a = b
    x, w = _es_nodes(a, max(a, 1.0), h, T1, T2, back)
    P.append(x); W.append(w)
    if back == "ld":
        return np.concatenate(P), np.concatenate(W)
    return [p for blk in P for p in blk], [w for blk in W for w in blk]


# ---------------------------------------------------------------------------
# derivative table
# ---------------------------------------------------------------------------
def phi_derivatives(stat: Statistics, zeta, alpha, order=3, back="ld", dps=30,
                    h=None, D=None, beta=1.0, check=True, coords="gamma", part="full"):
    """Return dict {(i, j): d^{i+j} phi_hat / d beta^i d gamma^j} for 0 <= i+j <= order.

    stat  : Statistics
    zeta  : m/T
    alpha : (m - mu)/T  (alpha = gamma + zeta; alpha > 0 for bosons)
    order : highest total derivative order (3 for the curvature, 4 for the
            independent Christoffel computation)
    back  : 'ld' (numpy long double) or 'mp' (mpmath, dps digits)
    coords: 'gamma' -> derivatives in (beta, gamma); 'alpha' -> in (beta, alpha),
            alpha = gamma + beta m (d/dbeta at fixed alpha brings eps - m)
    part  : 'full' -> phi; 'delta' -> exchange part phi - phi_classical
            (cancellation free, kinds 'bg' and 'tsallis' only; (0,0) entry omitted)
    """
    occ = occupation_derivs if part == "full" else delta_occupation_derivs
    if D is None:
        D = stat.D
    gamma = alpha - zeta
    if check:
        check_state(stat, zeta, gamma)
    if back == "ld":
        if h is None:
            h = 1.0 / 64
        p, w = _nodes(stat, zeta, alpha, h, "ld")
        z = LD(zeta)
        eps = np.sqrt(p * p + z * z)
        ek = p * p / (eps + z) if zeta > 0 else p
        # alpha enters directly (gamma = alpha - zeta would lose digits as alpha -> 0)
        y = LD(beta) * ek + (LD(alpha) + (LD(beta) - 1) * z)
        # overflow of exp/expm1 deep in the tail gives n = 0 exactly (harmless)
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            n = occ(y, stat, back="np")
            n = [np.nan_to_num(np.asarray(v, dtype=LD), nan=0.0) for v in n]
        base = w * p ** (D - 1)
        out = {}
        if part == "full":
            out[(0, 0)] = LD(beta) / D * np.sum(w * p ** (D + 1) * n[0] / eps)
        en = eps if coords == "gamma" else ek
        for k in range(1, order + 1):
            for i in range(k + 1):
                j = k - i
                out[(i, j)] = -np.sum(base * en ** i * n[k - 1])
        return out
    # mpmath
    with mp.workdps(dps):
        if h is None:
            # measured convergence (validation/precision_study.py): h = 1/32 gives
            # ~24 digits, 1/64 ~48 digits, 1/128 reaches 60+ digits
            h = mp.mpf(1) / (32 if dps <= 22 else 64 if dps <= 45 else 128)
        p, w = _nodes(stat, zeta, alpha, h, "mp")
        z = mp.mpf(zeta)
        g = mp.mpf(gamma)
        b = mp.mpf(beta)
        acc = {(i, k - i): mp.mpf(0) for k in range(1, order + 1) for i in range(k + 1)}
        acc[(0, 0)] = mp.mpf(0)
        for pk, wk in zip(p, w):
            eps = mp.sqrt(pk * pk + z * z)
            ek = pk * pk / (eps + z) if zeta > 0 else pk
            y = b * ek + (mp.mpf(alpha) + (b - 1) * z)
            n = occ(y, stat, back="mp")
            base = wk * pk ** (D - 1)
            if part == "full":
                acc[(0, 0)] += b / D * wk * pk ** (D + 1) * n[0] / eps
            en = eps if coords == "gamma" else ek
            epow = [mp.mpf(1)]
            for _ in range(order):
                epow.append(epow[-1] * en)
            for k in range(1, order + 1):
                nk = n[k - 1]
                for i in range(k + 1):
                    acc[(i, k - i)] -= base * epow[i] * nk
        if part != "full":
            acc.pop((0, 0))
        return {key: +val for key, val in acc.items()}


def with_antiparticles(stat, zeta, alpha, **kw):
    """phi_pm(beta, gamma) = phi(beta, gamma) + phi(beta, -gamma), derivatives.

    The antiparticle has gamma' = -gamma, i.e. alpha' = -gamma + zeta = 2 zeta - alpha.
    """
    gamma = alpha - zeta
    d1 = phi_derivatives(stat, zeta, alpha, **kw)
    d2 = phi_derivatives(stat, zeta, -gamma + zeta, **kw)
    return {k: d1[k] + (-1) ** k[1] * d2[k] for k in d1}


def to_float(d):
    return {k: float(v) for k, v in d.items()}
