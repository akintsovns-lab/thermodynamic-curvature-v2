"""Dilute limit: curvature, second virial coefficient and heat capacity (Sec. 4.1).

Conventions: phi = z A1(beta) + z^2 A2(beta) + O(z^3), z = e^{-gamma};
virial coefficient B2 = -A2/A1^2 (P/(rho T) = 1 + B2 rho + ...); cluster
coefficient b2 = A2/A1 (dimension of a density), so B2 = -b2/A1.  The two are
kept distinct throughout.  chi_n = (-d_beta)^n ln A1 are the cumulants of the
one-particle energy of the ideal classical reference gas; c_V = beta^2 chi_2.
"""
from __future__ import annotations

import mpmath as mp
import sympy as sp


# ------------------------------------------------------------------ symbolic
def symbolic_check_R0():
    """Verify symbolically (sympy) that Eq. (R0-general) equals Eq. (R0-virial).

    A1, B2 are arbitrary functions of beta; returns the simplified difference
    (0 if the identity holds).  This is a check of the algebra, not a proof of
    Proposition 3 (whose proof is the expansion in Appendix A.1).
    """
    b = sp.symbols("beta", positive=True)
    A1 = sp.Function("A1")(b)
    B2 = sp.Function("B2")(b)
    A2 = -B2 * A1 ** 2
    D_ = A1 * A1.diff(b, 2) - A1.diff(b) ** 2
    R0_general = (D_ * A2.diff(b, 2) - 2 * (A1 * A1.diff(b, 3) - A1.diff(b) * A1.diff(b, 2)) * A2.diff(b)
                  - 4 * (A1.diff(b, 2) ** 2 - A1.diff(b) * A1.diff(b, 3)) * A2) / (2 * D_ ** 2)
    lnA = sp.log(A1)
    chi2 = lnA.diff(b, 2)
    chi3 = -lnA.diff(b, 3)
    R0_virial = B2 - chi3 / chi2 ** 2 * B2.diff(b) - B2.diff(b, 2) / (2 * chi2)
    return sp.simplify(sp.expand(R0_general - R0_virial))


def symbolic_check_R0_determinant():
    """Expand Eq. (R) for phi = z A1 + z^2 A2 + z^3 A3 and check that the
    determinant starts at order z^4 and gives Eq. (R0-general)."""
    b, z = sp.symbols("beta z", positive=True)
    g = sp.symbols("gamma")
    A1, A2, A3 = (sp.Function(n)(b) for n in ("A1", "A2", "A3"))
    phi = sp.exp(-g) * A1 + sp.exp(-2 * g) * A2 + sp.exp(-3 * g) * A3
    d = {(i, j): sp.diff(phi, b, i, g, j) for i in range(4) for j in range(4) if 2 <= i + j <= 3}
    M = sp.Matrix([[d[(2, 0)], d[(1, 1)], d[(0, 2)]],
                   [d[(3, 0)], d[(2, 1)], d[(1, 2)]],
                   [d[(2, 1)], d[(1, 2)], d[(0, 3)]]])
    det = sp.expand(M.det().subs(sp.exp(-g), z))
    det = sp.expand(det)
    poly = sp.Poly(det, z)
    low = {k[0]: v for k, v in zip(poly.monoms(), poly.coeffs()) if k[0] <= 3}
    dg = sp.expand((d[(2, 0)] * d[(0, 2)] - d[(1, 1)] ** 2).subs(sp.exp(-g), z))
    c4 = poly.coeff_monomial(z ** 4)
    c2 = sp.Poly(dg, z).coeff_monomial(z ** 2)
    R0 = sp.simplify(-c4 / (2 * c2 ** 2))
    D_ = A1 * A1.diff(b, 2) - A1.diff(b) ** 2
    R0_general = (D_ * A2.diff(b, 2) - 2 * (A1 * A1.diff(b, 3) - A1.diff(b) * A1.diff(b, 2)) * A2.diff(b)
                  - 4 * (A1.diff(b, 2) ** 2 - A1.diff(b) * A1.diff(b, 3)) * A2) / (2 * D_ ** 2)
    return {"z^3 and lower terms": {k: sp.simplify(v) for k, v in low.items()},
            "R0 - R0_general": sp.simplify(R0 - R0_general)}


def power_law_R0_ratio(nu1, nu2):
    """R0/B2 for A1 ~ beta^-nu1, B2 ~ beta^nu2 (text below Eq. R0-virial)."""
    return (2 * nu1 - 3 * nu2 - nu2 ** 2) / (2 * nu1)


# ------------------------------------------------- relativistic ideal gas (D=3)
def lnA1(beta, m=1):
    """ln A1 up to a constant: A1 ~ m^2 K2(beta m)/beta (massless: beta^-3)."""
    if m == 0:
        return -3 * mp.log(beta)
    return mp.log(m ** 2 * mp.besselk(2, beta * m) / beta)


def cumulant(n, beta, m=1):
    """chi_n(beta) = (-d/dbeta)^n ln A1, by mpmath differentiation."""
    return (-1) ** n * mp.diff(lambda b: lnA1(b, m), beta, n)


def k_closed(zeta):
    """Dimensionless cumulants k_n = beta^n chi_n, Appendix A.1 closed forms."""
    zeta = mp.mpf(zeta)
    J = mp.besselk(1, zeta) / mp.besselk(2, zeta)
    k1 = 3 + zeta * J
    k2 = 3 + zeta ** 2 - 3 * zeta * J - zeta ** 2 * J ** 2
    k3 = (6 - 3 * zeta ** 2 + (6 * zeta - 2 * zeta ** 3) * J + 9 * zeta ** 2 * J ** 2
          + 2 * zeta ** 3 * J ** 3)
    return k1, k2, k3


def Xi(zeta):
    """Xi(zeta), Eq. (Xi), closed form.

    The closed-form cumulants cancel strongly for large zeta (k2 -> 3/2 from
    terms of size zeta^2); the working precision is raised by 2 log10(zeta)
    digits so that the result keeps the ambient precision.
    """
    zeta = mp.mpf(zeta)
    if zeta == 0:
        return mp.mpf(1)
    extra = 10 + int(4 * max(0, mp.log10(zeta)))
    with mp.extradps(extra):
        k1, k2, k3 = k_closed(zeta)
        K1, K2, _ = k_closed(2 * zeta)
        D1 = k1 - K1 / 2
        val = K2 / (4 * k2) + D1 ** 2 / k2 + k3 * D1 / k2 ** 2 - 1
    return +val


def Xi_from_cumulants(zeta):
    """Xi from the first form of Eq. (Xi) with cumulants by numerical differentiation."""
    b = mp.mpf(1)
    m = mp.mpf(zeta)
    c = {n: cumulant(n, b, m) for n in (1, 2, 3)}
    c2b = {n: cumulant(n, 2 * b, m) for n in (1, 2)}
    D1 = c[1] - c2b[1]
    return c2b[2] / c[2] + D1 ** 2 / c[2] + c[3] * D1 / c[2] ** 2 - 1


def r0(zeta):
    """Reduced dilute constant r0(zeta), Eq. (R0-quantum)."""
    zeta = mp.mpf(zeta)
    if zeta == 0:
        return mp.mpf(1) / 16
    return Xi(zeta) * mp.besselk(2, 2 * zeta) / (2 * zeta ** 2 * mp.besselk(2, zeta) ** 2)


def r0_UR(zeta):
    return (1 - zeta ** 2) / 16


def r0_NR(zeta):
    zeta = mp.mpf(zeta)
    return 5 / (16 * mp.sqrt(mp.pi)) * zeta ** -1.5 * (1 - 25 / (16 * zeta) - 1503 / (512 * zeta ** 2))


def B2_reduced(zeta, a):
    """g_s T^3 B2 / pi^2 ... returned as B2 * g_s * T^3 (T = 1), Eq. (B2)."""
    zeta = mp.mpf(zeta)
    if zeta == 0:
        return a * mp.pi ** 2 / 16
    return a * mp.pi ** 2 / (2 * zeta ** 2) * mp.besselk(2, 2 * zeta) / mp.besselk(2, zeta) ** 2


def Upsilon(zeta):
    """Upsilon(zeta) of Eq. (Rkappa): (beta^2/4)(2 chi2 + chi4/chi2 - chi3^2/chi2^2)."""
    b = mp.mpf(1)
    m = mp.mpf(zeta)
    c2, c3, c4 = (cumulant(n, b, m) for n in (2, 3, 4))
    return (2 * c2 + c4 / c2 - c3 ** 2 / c2 ** 2) / 4


def vdw_dilute_R0():
    """Dilute curvature of the classical NR monatomic van der Waals gas, B2 = b - a/T.

    Expands Eq. (R) directly (phi = z A1 + z^2 A2, A1 ~ beta^{-3/2}, A2 = -B2 A1^2) and
    returns R0 - (b + a/(3T)); 0 confirms R0 = b + a beta/3 (Sec. 6.1 of the revised paper).
    """
    import sympy as sp
    b, a, beta, t = sp.symbols("b a beta t", positive=True)
    A1 = beta ** sp.Rational(-3, 2)
    B2 = b - a * beta
    phi = t * A1 - t ** 2 * B2 * A1 ** 2          # t = z = e^{-gamma}
    g = sp.Symbol("g")
    ph = phi.subs(t, sp.exp(-g))
    d = lambda *v: sp.diff(ph, *v)  # noqa: E731
    M = sp.Matrix([[d(beta, 2), d(beta, g), d(g, 2)],
                   [d(beta, 3), d(beta, 2, g), d(beta, g, 2)],
                   [d(beta, 2, g), d(beta, g, 2), d(g, 3)]])
    G = sp.Matrix([[d(beta, 2), d(beta, g)], [d(beta, g), d(g, 2)]])
    R = (-M.det() / (2 * G.det() ** 2)).subs(g, -sp.log(t))
    R0 = sp.limit(sp.simplify(R), t, 0)
    return sp.simplify(R0 - (b + a * beta / 3))
