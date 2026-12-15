"""Metric and scalar curvature on the (beta, gamma) plane.

Notation of the revised manuscript:
  * g^FR_ij, R^FR : Hessian of ln Z / V for Maxwell-Juttner, Fermi-Dirac and
                    Bose-Einstein statistics (Fisher-Rao = Ruppeiner metric);
  * g^chi_ij, R^chi : the same Hessian construction for the Tsallis, escort and
                    Kaniadakis occupations (susceptibility metric).
Numerically both are g_ij = d_i d_j phi; the distinction is interpretational and
is carried by `metric_kind()`.

Two independent curvature computations, same sign convention (R = +2 for the
unit two-sphere, i.e. R is twice the Gaussian curvature; Ruppeiner's R_Rup = -R):

  (A) ricci_scalar_hessian      : Eq. (R), the 3x3 determinant of second and third
                                  derivatives of phi (valid for Hessian metrics);
  (B) ricci_scalar_christoffel  : generic Riemannian formula from g_ij, d_k g_ij
                                  and d_k d_l g_ij (uses fourth derivatives of phi),
                                  Christoffel symbols -> Riemann -> Ricci -> R.
  (B) is valid for any metric and is tested on the round sphere.
"""
from __future__ import annotations

import itertools

import mpmath as mp
import numpy as np


def metric_kind(stat) -> str:
    return "FR" if stat.kind == "bg" else "chi"


def metric(d):
    """g_ij = phi_ij in coordinates (beta, gamma); index 0 = beta, 1 = gamma."""
    return [[d[(2, 0)], d[(1, 1)]], [d[(1, 1)], d[(0, 2)]]]


def det_metric(d):
    return d[(2, 0)] * d[(0, 2)] - d[(1, 1)] ** 2


def ricci_scalar_hessian(d):
    """Method (A): Eq. (R) of the manuscript."""
    M = [[d[(2, 0)], d[(1, 1)], d[(0, 2)]],
         [d[(3, 0)], d[(2, 1)], d[(1, 2)]],
         [d[(2, 1)], d[(1, 2)], d[(0, 3)]]]
    det3 = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    dg = det_metric(d)
    return -det3 / (2 * dg ** 2)


def hessian_rows(d):
    return ([d[(2, 0)], d[(1, 1)], d[(0, 2)]],
            [d[(3, 0)], d[(2, 1)], d[(1, 2)]],
            [d[(2, 1)], d[(1, 2)], d[(0, 3)]])


def _phi(d, idx):
    """phi with derivative multi-index idx (tuple of 0=beta, 1=gamma)."""
    i = sum(1 for k in idx if k == 0)
    j = len(idx) - i
    return d[(i, j)]


def ricci_scalar_from_metric(g, dg, ddg):
    """Generic 2D Ricci scalar from metric arrays.

    g[a][b], dg[c][a][b] = d_c g_ab, ddg[c][e][a][b] = d_c d_e g_ab.
    Convention: R^a_{bcd} = d_c Gamma^a_{db} - d_d Gamma^a_{cb}
                + Gamma^a_{ce} Gamma^e_{db} - Gamma^a_{de} Gamma^e_{cb},
    Ric_bd = R^a_{bad}, R = g^{bd} Ric_bd  (unit sphere: R = +2).
    Works for floats, numpy long doubles and mpmath numbers.
    """
    n = 2
    det = g[0][0] * g[1][1] - g[0][1] * g[1][0]
    gi = [[g[1][1] / det, -g[0][1] / det], [-g[1][0] / det, g[0][0] / det]]
    # derivative of the inverse: d_c g^{ab} = -g^{ae} d_c g_ef g^{fb}
    dgi = [[[-sum(gi[a][e] * dg[c][e][f] * gi[f][b] for e in range(n) for f in range(n))
             for b in range(n)] for a in range(n)] for c in range(n)]
    # Christoffel of the first kind and its derivative
    def G1(dd, b, c):  # Gamma_{d b c}
        return (dg[b][dd][c] + dg[c][dd][b] - dg[dd][b][c]) / 2

    def dG1(e, dd, b, c):  # d_e Gamma_{d b c}
        return (ddg[e][b][dd][c] + ddg[e][c][dd][b] - ddg[e][dd][b][c]) / 2

    Gam = [[[sum(gi[a][dd] * G1(dd, b, c) for dd in range(n)) for c in range(n)]
            for b in range(n)] for a in range(n)]
    dGam = [[[[sum(dgi[e][a][dd] * G1(dd, b, c) + gi[a][dd] * dG1(e, dd, b, c)
                   for dd in range(n))
               for c in range(n)] for b in range(n)] for a in range(n)] for e in range(n)]

    def Riem(a, b, c, dd):
        val = dGam[c][a][dd][b] - dGam[dd][a][c][b]
        val += sum(Gam[a][c][e] * Gam[e][dd][b] - Gam[a][dd][e] * Gam[e][c][b] for e in range(n))
        return val

    Ric = [[sum(Riem(a, b, a, dd) for a in range(n)) for dd in range(n)] for b in range(n)]
    return sum(gi[b][dd] * Ric[b][dd] for b in range(n) for dd in range(n))


def ricci_scalar_christoffel(d):
    """Method (B): generic Christoffel/Ricci computation for g_ij = phi_ij.

    Needs the derivative table up to order 4.
    """
    n = 2
    g = [[_phi(d, (a, b)) for b in range(n)] for a in range(n)]
    dg = [[[_phi(d, (c, a, b)) for b in range(n)] for a in range(n)] for c in range(n)]
    ddg = [[[[_phi(d, (c, e, a, b)) for b in range(n)] for a in range(n)]
            for e in range(n)] for c in range(n)]
    return ricci_scalar_from_metric(g, dg, ddg)


def sphere_test(theta=0.7, radius=1.3):
    """R of the round 2-sphere of given radius in (theta, phi) coordinates."""
    r2 = radius ** 2
    s, c = np.sin(theta), np.cos(theta)
    g = [[r2, 0.0], [0.0, r2 * s * s]]
    dg = [[[0.0, 0.0], [0.0, 2 * r2 * s * c]], [[0.0, 0.0], [0.0, 0.0]]]
    ddg = [[[[0.0, 0.0], [0.0, 2 * r2 * (c * c - s * s)]], [[0.0, 0.0], [0.0, 0.0]]],
           [[[0.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 0.0]]]]
    return ricci_scalar_from_metric(g, dg, ddg)


# ---------------------------------------------------------------------------
# cancellation-free determinant (Appendix B of the manuscript)
# ---------------------------------------------------------------------------
def _det3(r1, r2, r3):
    return (r1[0] * (r2[1] * r3[2] - r2[2] * r3[1])
            - r1[1] * (r2[0] * r3[2] - r2[2] * r3[0])
            + r1[2] * (r2[0] * r3[1] - r2[1] * r3[0]))


def ricci_scalar_cancellation_free(stat, d, dd, gamma, beta=1.0, zeta=0.0, coords="gamma", alpha=None):
    """R from det(d1, d2, d_X)/X^gamma, with d_X evaluated on the exchange part only.

    d  : full derivative table (order >= 3) in (beta, gamma)
    dd : derivative table of the exchange part phi - phi_classical (order >= 3)
    BG statistics   : translation X = d_gamma, omega = -1, varpi = 0 (ref. MJ);
    bare Tsallis    : dilation X = beta d_beta + gbar d_gamma, gbar = gamma + 1/(q-1),
                      varpi = 1, omega = (q-2)/(q-1) (ref. classical Tsallis).
    The classical reference satisfies X phi = omega phi exactly, so its d_X row
    vanishes identically and only the exchange part contributes.
    In the affine coordinates (beta, alpha), alpha = gamma + beta m, the same field
    has X^alpha = X^gamma + m X^beta (= alpha + 1/(q-1) for the Tsallis dilation).
    """
    d1, d2, d3 = hessian_rows(d)
    e1, e2, e3 = hessian_rows(dd)
    # carry the parameters in the arithmetic of the tables (mpmath or long double)
    if isinstance(d1[0], mp.mpf):
        cast = mp.mpf
    else:
        cast = np.longdouble
    beta, gamma, zeta = cast(beta), cast(gamma), cast(zeta)
    if stat.kind == "bg":
        Xb, Xg, varpi, omega = 0, 1, 0, -1
    elif stat.kind == "tsallis":
        q = cast(stat.q)
        Xb, Xg, varpi = beta, gamma + 1 / (q - 1), 1
        if coords == "alpha":
            # X^alpha = alpha + 1/(q-1) at beta = 1 (alpha passed exactly when available)
            Xg = (cast(alpha) + (beta - 1) * zeta if alpha is not None else gamma + zeta * beta) + 1 / (q - 1)
        omega = (q - 2) / (q - 1)
    else:
        raise ValueError("cancellation-free row implemented for 'bg' and 'tsallis'")
    dX = [Xb * e2[k] + Xg * e3[k] - (omega - 2 * varpi) * e1[k] for k in range(3)]
    return -_det3(d1, d2, dX) / Xg / (2 * det_metric(d) ** 2)
