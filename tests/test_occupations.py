"""Occupations: closed-form derivatives vs sympy, limits q->1 and kappa->0."""
import mpmath as mp
import numpy as np
import pytest
import sympy as sp

from npbgeom.domain_checks import DomainError
from npbgeom.occupations import Statistics as S, delta_occupation_derivs, occupation_derivs

mp.mp.dps = 50  # exact-enough parameters for the 30-digit comparison
y = sp.symbols("y")
CASES = [(S("bg", 1), 1 / (sp.exp(y) + 1)), (S("bg", -1), 1 / (sp.exp(y) - 1)), (S("bg", 0), sp.exp(-y)),
         (S("tsallis", 1, q=mp.mpf(6) / 5), 1 / ((1 + sp.Rational(1, 5) * y) ** 5 + 1)),
         (S("tsallis", -1, q=mp.mpf(6) / 5), 1 / ((1 + sp.Rational(1, 5) * y) ** 5 - 1)),
         (S("tsallis", 0, q=mp.mpf(6) / 5), (1 + sp.Rational(1, 5) * y) ** -5),
         (S("escort", -1, q=mp.mpf(6) / 5), (1 / ((1 + sp.Rational(1, 5) * y) ** 5 - 1)) ** sp.Rational(6, 5)),
         (S("kaniadakis", 1, kappa=mp.mpf(1) / 5), 1 / (sp.exp(sp.asinh(y / 5) * 5) + 1)),
         (S("kaniadakis", -1, kappa=mp.mpf(1) / 5), 1 / (sp.exp(sp.asinh(y / 5) * 5) - 1)),
         (S("kaniadakis", 0, kappa=mp.mpf(1) / 5), sp.exp(-sp.asinh(y / 5) * 5))]


@pytest.mark.parametrize("st,expr", CASES, ids=lambda c: c.label() if isinstance(c, S) else "")
@pytest.mark.parametrize("yv", [0.3, 2.0, 15.0])
def test_derivatives_against_sympy(st, expr, yv):
    with mp.workdps(40):
        got = occupation_derivs(mp.mpf(str(yv)), st, back="mp")
        for k in range(4):
            ref = sp.N(sp.diff(expr, y, k).subs(y, sp.Rational(str(yv))), 40)
            assert abs(got[k] - mp.mpf(str(ref))) <= mp.mpf(10) ** -30 * max(1, abs(mp.mpf(str(ref))))


def test_exchange_part_without_cancellation():
    for st in (S("bg", 1), S("bg", -1), S("tsallis", 1, q=mp.mpf(11) / 10), S("tsallis", -1, q=mp.mpf(11) / 10)):
        with mp.workdps(60):
            for yv in (0.5, 5, 50):
                full = occupation_derivs(mp.mpf(yv), st, back="mp")
                cl = occupation_derivs(mp.mpf(yv), S(st.kind, 0, q=st.q), back="mp")
                dl = delta_occupation_derivs(mp.mpf(yv), st, back="mp")
                for k in range(4):
                    assert abs(dl[k] - (full[k] - cl[k])) <= mp.mpf(10) ** -45 * abs(cl[k])


@pytest.mark.parametrize("a", [1, -1, 0])
def test_limits_q_to_1_and_kappa_to_0(a):
    yv = np.array([0.5, 2.0, 6.0], dtype=np.longdouble)
    bg = occupation_derivs(yv, S("bg", a))[0]
    for eps in (1e-4, 1e-6):
        ts = occupation_derivs(yv, S("tsallis", a, q=1 + eps))[0]
        ka = occupation_derivs(yv, S("kaniadakis", a, kappa=eps))[0]
        assert np.all(np.abs(ts / bg - 1) < 50 * eps)
        assert np.all(np.abs(ka / bg - 1) < 50 * eps)


@pytest.mark.parametrize("kw", [dict(kind="tsallis", q=1.25), dict(kind="tsallis", q=1.3), dict(kind="tsallis", q=0.9),
                                dict(kind="kaniadakis", kappa=0.25), dict(kind="kaniadakis", kappa=0.3),
                                dict(kind="kaniadakis", kappa=-0.1), dict(kind="escort", q=1.34)])
def test_divergent_moments_rejected(kw):
    with pytest.raises(DomainError):
        S(a=1, **kw)


def test_invalid_parameters():
    with pytest.raises(ValueError):
        S("bg", 2)
    with pytest.raises(ValueError):
        S("foo", 0)
    with pytest.raises(ValueError):
        S("tsallis", 0)
    from npbgeom.curvature import R_hat
    with pytest.raises(DomainError):
        R_hat(S("bg", -1), 1.0, -0.1)       # Bose gas beyond condensation
