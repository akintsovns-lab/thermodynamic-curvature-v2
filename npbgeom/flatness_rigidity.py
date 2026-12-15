"""Symbolic and numerical checks of the flatness criterion and of rigidity (Sec. 3).

Symbolic examples are CHECKS of the statements, not proofs; the proofs are those
of the manuscript (Proposition 1, Corollary 1, Appendix A.3).

Discrete densities of states with rational energies are used so that sympy can
simplify exactly; a continuous density of states is a limit of such sums.
"""
from __future__ import annotations

import sympy as sp

b, g = sp.symbols("beta gamma", real=True)


def R_sym(phi):
    """Eq. (R) for a symbolic potential phi(beta, gamma)."""
    d = lambda i, j: sp.diff(phi, b, i, g, j) if (i or j) else phi
    M = sp.Matrix([[d(2, 0), d(1, 1), d(0, 2)],
                   [d(3, 0), d(2, 1), d(1, 2)],
                   [d(2, 1), d(1, 2), d(0, 3)]])
    detg = d(2, 0) * d(0, 2) - d(1, 1) ** 2
    return -M.det() / (2 * detg ** 2)


def R_christoffel_sym(phi):
    """Generic Christoffel/Ricci scalar for g_ij = d_i d_j phi (independent of Eq. R)."""
    x = [b, g]
    G = sp.Matrix(2, 2, lambda i, j: sp.diff(phi, x[i], x[j]))
    Gi = G.inv()
    Gam = [[[sum(Gi[a, dd] * (sp.diff(G[dd, c], x[bb]) + sp.diff(G[dd, bb], x[c]) - sp.diff(G[bb, c], x[dd]))
                 for dd in range(2)) / 2 for c in range(2)] for bb in range(2)] for a in range(2)]

    def Riem(a, bb, c, dd):
        v = sp.diff(Gam[a][dd][bb], x[c]) - sp.diff(Gam[a][c][bb], x[dd])
        v += sum(Gam[a][c][e] * Gam[e][dd][bb] - Gam[a][dd][e] * Gam[e][c][bb] for e in range(2))
        return v

    Ric = sp.Matrix(2, 2, lambda bb, dd: sum(Riem(a, bb, a, dd) for a in range(2)))
    return sum(Gi[i, j] * Ric[i, j] for i in range(2) for j in range(2))


def check_convention_generic():
    """Eq. (R) == Christoffel Ricci scalar for a generic phi (symbolic).

    The derivatives of the generic function phi(beta, gamma) up to fourth order
    are replaced by independent symbols, and the difference of the two
    expressions is reduced to a single rational function with sp.cancel.
    Returns 0 if Eq. (R) is identical to the Christoffel/Ricci scalar (fourth
    derivatives cancel identically).
    """
    f = sp.Function("f")(b, g)
    expr = R_sym(f) - R_christoffel_sym(f)
    reps = {}
    for i in range(5):
        for j in range(5 - i):
            if i + j >= 2:
                reps[sp.Derivative(f, *([b] * i + [g] * j))] = sp.Symbol(f"f{i}{j}")
    # replace highest orders first so that sympy does not match partial derivatives
    for key in sorted(reps, key=lambda d: -len(d.variables)):
        expr = expr.subs(key, reps[key])
    return sp.cancel(sp.together(expr))


ENERGIES = (sp.Rational(1), sp.Rational(3, 2), sp.Rational(7, 2))
WEIGHTS = (sp.Rational(1), sp.Rational(2), sp.Rational(5, 3))


def phi_from_F(F, energies=ENERGIES, weights=WEIGHTS):
    return sum(c * F(b * e + g) for e, c in zip(energies, weights))


def _N(expr, point, dps=60):
    """Evaluate a symbolic expression at (beta, gamma) = point with dps digits."""
    return sp.N(expr.subs({b: point[0], g: point[1]}), dps)


def R_at(phi, point, dps=60):
    """Eq. (R) with symbolic derivatives, evaluated numerically at dps digits."""
    d = {}
    for i in range(4):
        for j in range(4 - i):
            if i + j >= 2:
                d[(i, j)] = _N(sp.diff(phi, b, i, g, j), point, dps)
    M = sp.Matrix([[d[(2, 0)], d[(1, 1)], d[(0, 2)]],
                   [d[(3, 0)], d[(2, 1)], d[(1, 2)]],
                   [d[(2, 1)], d[(1, 2)], d[(0, 3)]]])
    detg = d[(2, 0)] * d[(0, 2)] - d[(1, 1)] ** 2
    return sp.N(-M.det() / (2 * detg ** 2), dps)


POINTS = ((sp.Rational(1), sp.Rational(1, 3)), (sp.Rational(7, 10), sp.Rational(-1, 5)),
          (sp.Rational(2), sp.Rational(3)))


def check_flat_examples(dps=60):
    """Corollary 1 for discrete densities of states (three levels), and counterexamples.

    Returns {case: [R at the three test points]} evaluated with dps digits:
    MJ, classical Tsallis and escort should be zero to ~dps digits; the
    anisotropic dilation and the three-level FD gas should be non-zero; the
    two-level FD gas should be zero (flat without an affine homothety).
    """
    q = sp.Rational(6, 5)
    cases = {
        "MJ": phi_from_F(lambda y: sp.exp(-y)),
        "classical Tsallis q=6/5": phi_from_F(lambda y: (1 + (q - 1) * y) ** ((q - 2) / (q - 1)) / (2 - q)),
        "escort q=6/5": phi_from_F(lambda y: (1 + (q - 1) * y) ** (-1 / (q - 1))),
        "anisotropic beta^2 exp(-gamma/beta^2) (non-zero expected)": b ** 2 * sp.exp(-g / b ** 2),
        "two-level FD (flat, no homothety)": phi_from_F(lambda y: sp.log(1 + sp.exp(-y)),
                                                         ENERGIES[:2], WEIGHTS[:2]),
        "three-level FD (non-zero expected)": phi_from_F(lambda y: sp.log(1 + sp.exp(-y))),
    }
    return {k: [R_at(v, p, dps) for p in POINTS] for k, v in cases.items()}


def first_order_deltaR(n, energies=ENERGIES, weights=WEIGHTS, point=(sp.Rational(1), sp.Rational(1, 3)),
                       dps=60):
    """First-order curvature delta R[y^n] for F = e^{-y}(1 + eps y^n).

    delta R is obtained as a central difference in eps with eps = 10^-20 at 60
    digits (error O(eps^2) ~ 1e-40), and compared with the Hankel prediction for
    n = 3, -3 beta^2 H3/(2 z H2^2).
    """
    eps = sp.Rational(1, 10 ** 20)
    Rp = R_at(phi_from_F(lambda y: sp.exp(-y) * (1 + eps * y ** n), energies, weights), point, dps)
    Rm = R_at(phi_from_F(lambda y: sp.exp(-y) * (1 - eps * y ** n), energies, weights), point, dps)
    dR = sp.N((Rp - Rm) / (2 * eps), dps)
    M = [sum(c * e ** k * sp.exp(-b * e) for e, c in zip(energies, weights)) for k in range(5)]
    H2 = sp.Matrix(2, 2, lambda i, j: M[i + j]).det()
    H3 = sp.Matrix(3, 3, lambda i, j: M[i + j]).det()
    pred = _N(-3 * b ** 2 * H3 / (2 * sp.exp(-g) * H2 ** 2), point, dps)
    return dR, pred


def tsallis_kaniadakis_first_order():
    """Expansions F_q and F_kappa of Sec. 3 (classical branches); residuals should be 0."""
    y, e = sp.symbols("y epsilon", positive=True)
    Fq = (1 + e * y) ** ((e - 1) / e) / (1 - e)
    sq = sp.series(Fq * sp.exp(y), e, 0, 2).removeO()
    tq = sp.simplify(sp.expand(sq - (1 + e / 2 * (y ** 2 + 2 * y + 2))))
    k = sp.symbols("kappa", positive=True)
    ser = sp.series(sp.exp(sp.asinh(-k * y) / k) * sp.exp(y), k, 0, 3).removeO()
    t = sp.symbols("t", positive=True)
    Fk = sp.integrate(sp.expand(sp.exp(-t) * ser.subs(y, t)), (t, y, sp.oo))
    tk = sp.simplify(sp.expand(Fk * sp.exp(y) - (1 + k ** 2 / 6 * (y ** 3 + 3 * y ** 2 + 6 * y + 6))))
    return {"Tsallis first-order residual": tq, "Kaniadakis first-order residual": tk}


def second_order_tsallis_cancellation(point=(sp.Rational(1), sp.Rational(1, 3)), dps=60):
    """Classical Tsallis gas, F expanded in eps = q - 1.

    Returns the eps^2 coefficient of R (estimated from R(eps)/eps^2 at eps = 1e-12)
    for (i) F expanded consistently to O(eps^2) and (ii) F truncated at O(eps).
    (i) should vanish (exact R = 0); (ii) is the truncation artefact.
    """
    yy, e = sp.symbols("y epsilon")
    Fq = (1 + e * yy) ** ((e - 1) / e) / (1 - e)
    F2 = sp.series(Fq * sp.exp(yy), e, 0, 3).removeO()
    F1 = sp.series(Fq * sp.exp(yy), e, 0, 2).removeO()
    ev = sp.Rational(1, 10 ** 12)
    out = {}
    for name, Fs in (("consistent O(eps^2)", F2), ("truncated O(eps)", F1)):
        Fe = Fs.subs(e, ev)
        R = R_at(phi_from_F(lambda u: sp.exp(-u) * Fe.subs(yy, u)), point, dps)
        out[name] = sp.N(R / ev ** 2, 15)
    return out
