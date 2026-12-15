"""Occupation functions of the master family, Eq. (2.3) [eq:master] of the manuscript.

    n_{sigma,a}(y) = 1 / (1/e_sigma(-y) + a),   a in {+1, -1, 0},
    sigma in {0 (BG), q (Tsallis), kappa (Kaniadakis)},  y = beta*(eps - mu),

plus the escort (thermodynamically consistent) Tsallis weight n_{q,a}^q.

For every statistics the module returns n(y) and its first three derivatives
with respect to y. This is all that is needed for derivatives of the Massieu
potential up to fourth order, phi_{beta^i gamma^j} = -<eps^i n^{(i+j-1)}>.

Two back ends share one interface: 'np' (numpy, double precision) and 'mp'
(mpmath, arbitrary precision).  Every non-classical occupation is written as
n = 1/(u + a) with u = exp(L(y)), and the derivatives are expressed through
v = exp(-L), r = 1/(1 + a v) and L', L'', L''', so that no quantity of size
u = 1/v is ever formed (no overflow deep in the tail).  Bose denominators use
expm1.  The closed forms were checked against sympy differentiation
(tests/test_occupations.py).
"""
from __future__ import annotations

from dataclasses import dataclass

import mpmath as mp
import numpy as np

from . import domain_checks as dc

STAT_KINDS = ("bg", "tsallis", "escort", "kaniadakis")


@dataclass(frozen=True)
class Statistics:
    """Specification of an occupation.

    kind : 'bg' | 'tsallis' | 'escort' | 'kaniadakis'
    a    : +1 (Fermi), -1 (Bose), 0 (classical)
    q    : Tsallis index (kinds 'tsallis', 'escort'), q > 1
    kappa: Kaniadakis index (kind 'kaniadakis'), kappa > 0
    """

    kind: str = "bg"
    a: int = 0
    q: float | None = None
    kappa: float | None = None
    D: int = 3

    def __post_init__(self):
        if self.kind not in STAT_KINDS:
            raise ValueError(f"unknown statistics kind {self.kind!r}")
        if self.a not in (-1, 0, 1):
            raise ValueError("a must be +1 (FD), -1 (BE) or 0 (classical)")
        if self.kind in ("tsallis", "escort"):
            if self.q is None:
                raise ValueError("Tsallis statistics need q")
            dc.check_q(self.q, escort=(self.kind == "escort"), D=self.D)
        if self.kind == "kaniadakis":
            if self.kappa is None:
                raise ValueError("Kaniadakis statistics need kappa")
            dc.check_kappa(self.kappa, D=self.D)

    @property
    def tail_exponent(self):
        """tau such that n ~ y^{-tau} at large y (None for exponential tails)."""
        if self.kind == "tsallis":
            return 1.0 / (self.q - 1.0)
        if self.kind == "escort":
            return self.q / (self.q - 1.0)
        if self.kind == "kaniadakis":
            return 1.0 / self.kappa
        return None

    def label(self) -> str:
        s = {1: "FD", -1: "BE", 0: "cl"}[self.a]
        if self.kind == "bg":
            return {1: "FD", -1: "BE", 0: "MJ"}[self.a]
        if self.kind == "tsallis":
            return f"Tsallis-{s}(q={self.q})"
        if self.kind == "escort":
            return f"escort-{s}(q={self.q})"
        return f"Kaniadakis-{s}(kappa={self.kappa})"


def _n_from_L(v, L1, L2, L3, a):
    """n, n', n'', n''' for n = 1/(e^L + a), given v = e^{-L} and L', L'', L'''.

    With r = 1/(1 + a v) (so that n = v r and u n = r):
      n'   = -L1 n r
      n''  = n r [2 L1^2 r - (L1^2 + L2)]
      n''' = n r [-6 L1^3 r^2 + 6 L1 (L1^2 + L2) r - (L1^3 + 3 L1 L2 + L3)]
    """
    r = 1 / (1 + a * v)
    n = v * r
    n1 = -L1 * n * r
    n2 = n * r * (2 * L1 ** 2 * r - (L1 ** 2 + L2))
    n3 = n * r * (-6 * L1 ** 3 * r ** 2 + 6 * L1 * (L1 ** 2 + L2) * r
                  - (L1 ** 3 + 3 * L1 * L2 + L3))
    return n, n1, n2, n3


# --------------------------- Boltzmann-Gibbs --------------------------------
def _bg(y, a, back):
    if back == "np":
        y = np.asarray(y)
        exp, expm1 = np.exp, np.expm1
    else:
        exp, expm1 = mp.exp, mp.expm1
    if a == 0:
        n = exp(-y)
        return n, -n, n, -n
    if a == -1:
        n = 1 / expm1(y)                      # stable as y -> 0+
    else:
        if back == "np":
            e = np.exp(-np.abs(y))
            n = np.where(y > 0, e / (1 + e), 1 / (1 + e))
        else:
            n = mp.exp(-y) / (1 + mp.exp(-y)) if y > 0 else 1 / (mp.exp(y) + 1)
    # n' = -n(1 - a n); n'' = -n'(1 - 2 a n); n''' = -n''(1 - 2 a n) + 2 a n'^2
    n1 = -n * (1 - a * n)
    n2 = -n1 * (1 - 2 * a * n)
    n3 = -n2 * (1 - 2 * a * n) + 2 * a * n1 * n1
    return n, n1, n2, n3


# ------------------------------- Tsallis ------------------------------------
# n_{q,a} = 1/(s^tau + a), s = 1 + (q-1) y, tau = 1/(q-1):
# L = tau ln s, L' = 1/s, L'' = -(q-1)/s^2, L''' = 2 (q-1)^2/s^3
def _pw(back):
    return (lambda b, e: np.power(b, e)) if back == "np" else (lambda b, e: mp.power(b, e))


def _tsallis(y, a, q, back):
    qm1 = q - 1
    tau = 1 / qm1
    s = 1 + qm1 * (np.asarray(y) if back == "np" else y)
    pw = _pw(back)
    if a == 0:
        n = pw(s, -tau)
        n1 = -tau * qm1 * pw(s, -tau - 1)
        n2 = tau * (tau + 1) * qm1 ** 2 * pw(s, -tau - 2)
        n3 = -tau * (tau + 1) * (tau + 2) * qm1 ** 3 * pw(s, -tau - 3)
        return n, n1, n2, n3
    return _n_from_L(pw(s, -tau), 1 / s, -qm1 / s ** 2, 2 * qm1 ** 2 / s ** 3, a)


def _escort(y, a, q, back):
    """Escort weight N = n_{q,a}^q and its derivatives."""
    n, n1, n2, n3 = _tsallis(y, a, q, back)
    pw = _pw(back)
    N = pw(n, q)
    N1 = q * pw(n, q - 1) * n1
    N2 = q * (q - 1) * pw(n, q - 2) * n1 ** 2 + q * pw(n, q - 1) * n2
    N3 = (q * (q - 1) * (q - 2) * pw(n, q - 3) * n1 ** 3
          + 3 * q * (q - 1) * pw(n, q - 2) * n1 * n2
          + q * pw(n, q - 1) * n3)
    return N, N1, N2, N3


# ----------------------------- Kaniadakis -----------------------------------
# e_kappa(y) = exp(L), L = asinh(kappa y)/kappa:
# L' = 1/S, L'' = -kappa^2 y/S^3, L''' = kappa^2 (2 kappa^2 y^2 - 1)/S^5, S = sqrt(1+kappa^2 y^2)
def _kaniadakis(y, a, kappa, back):
    if back == "np":
        y = np.asarray(y)
        S = np.sqrt(1 + (kappa * y) ** 2)
        L = np.arcsinh(kappa * y) / kappa
        exp = np.exp
    else:
        S = mp.sqrt(1 + (kappa * y) ** 2)
        L = mp.asinh(kappa * y) / kappa
        exp = mp.exp
    L1 = 1 / S
    L2 = -kappa ** 2 * y / S ** 3
    L3 = kappa ** 2 * (2 * kappa ** 2 * y ** 2 - 1) / S ** 5
    v = exp(-L)
    if a == 0:
        return v, -L1 * v, (L1 ** 2 - L2) * v, (-L1 ** 3 + 3 * L1 * L2 - L3) * v
    return _n_from_L(v, L1, L2, L3, a)


def _par(x, back):
    """Deformation parameter in the arithmetic of the back end."""
    if back == "np":
        return np.longdouble(mp.nstr(x, 25)) if isinstance(x, mp.mpf) else np.longdouble(x)
    return mp.mpf(x)


def occupation_derivs(y, stat: Statistics, back: str = "np"):
    """Return (n, n', n'', n''') at y for the given statistics ('np' or 'mp')."""
    if stat.kind == "bg":
        return _bg(y, stat.a, back)
    if stat.kind == "tsallis":
        return _tsallis(y, stat.a, _par(stat.q, back), back)
    if stat.kind == "escort":
        return _escort(y, stat.a, _par(stat.q, back), back)
    if stat.kind == "kaniadakis":
        return _kaniadakis(y, stat.a, _par(stat.kappa, back), back)
    raise ValueError(stat.kind)


def occupation(y, stat: Statistics, back: str = "np"):
    return occupation_derivs(y, stat, back)[0]


def deformed_exp(x, kind, par, back="np"):
    """e_q(x) or e_kappa(x) of Eq. (deformed-exp)."""
    if kind == "tsallis":
        q = par
        if back == "np":
            b = np.maximum(1 + (1 - q) * np.asarray(x, float), 0.0)
            return np.power(b, 1 / (1 - q))
        b = max(1 + (1 - q) * x, 0)
        return mp.power(b, 1 / (1 - q))
    if kind == "kaniadakis":
        k = par
        if back == "np":
            return np.exp(np.arcsinh(k * np.asarray(x, float)) / k)
        return mp.exp(mp.asinh(k * x) / k)
    raise ValueError(kind)


# ---------------------------------------------------------------------------
# exchange part delta n = n_{sigma,a} - n_{sigma,0}, computed without cancellation
# ---------------------------------------------------------------------------
def _poly_div_r_minus_1(coeffs):
    """Given P(r) = sum c_m r^m, return coefficients of (P(r) - P(1))/(r - 1)."""
    deg = len(coeffs) - 1
    out = [0] * max(deg, 1)
    # (r^m - 1)/(r - 1) = sum_{l<m} r^l
    for m, c in enumerate(coeffs):
        for l in range(m):
            out[l] = out[l] + c
    return out


def _polyval(coeffs, r):
    acc = 0
    for c in reversed(coeffs):
        acc = acc * r + c
    return acc


def _delta_from_L(v, L1, L2, L3, a):
    """delta n^{(k)} = v [P_k(r) - P_k(1)] = v (r - 1) Q_k(r), with r - 1 = -a v r."""
    r = 1 / (1 + a * v)
    A = L1 ** 2 + L2
    B = L1 ** 3 + 3 * L1 * L2 + L3
    P0 = [0, 1]                                   # n = v r
    P1 = [0, 0, -L1]                              # n' = -L1 v r^2
    P2 = [0, 0, -A, 2 * L1 ** 2]                  # n'' = v r^2 (2 L1^2 r - A)
    P3 = [0, 0, -B, 6 * L1 * A, -6 * L1 ** 3]     # n'''
    rm1 = -a * v * r
    return tuple(v * rm1 * _polyval(_poly_div_r_minus_1(P), r) for P in (P0, P1, P2, P3))


def delta_occupation_derivs(y, stat: Statistics, back: str = "np"):
    """Exchange part of the occupation and its derivatives (BG and bare Tsallis)."""
    if stat.a == 0:
        raise ValueError("classical occupation has no exchange part")
    if stat.kind == "bg":
        if back == "np":
            y = np.asarray(y)
            v = np.exp(-y)
            one = np.ones_like(y)
        else:
            v = mp.exp(-y)
            one = mp.mpf(1)
        return _delta_from_L(v, one, 0 * one, 0 * one, stat.a)
    if stat.kind == "tsallis":
        qm1 = _par(stat.q, back) - 1
        tau = 1 / qm1
        s = 1 + qm1 * (np.asarray(y) if back == "np" else y)
        pw = _pw(back)
        return _delta_from_L(pw(s, -tau), 1 / s, -qm1 / s ** 2, 2 * qm1 ** 2 / s ** 3, stat.a)
    raise ValueError("cancellation-free exchange part implemented for 'bg' and 'tsallis'")
