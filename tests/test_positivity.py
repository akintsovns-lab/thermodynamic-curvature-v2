"""Lemma (positivity): w = -n' > 0 and det g = I0 I2 - I1^2 > 0 for all occupations."""
import numpy as np
import pytest
from npbgeom.occupations import Statistics, occupation_derivs
from npbgeom.moments import phi_derivatives, to_float

CASES = [("bg", 1, {}), ("bg", -1, {}), ("bg", 0, {}), ("tsallis", 1, {"q": 1.2}), ("tsallis", -1, {"q": 1.2}),
         ("escort", -1, {"q": 1.2}), ("kaniadakis", 1, {"kappa": 0.2}), ("kaniadakis", -1, {"kappa": 0.2})]


@pytest.mark.parametrize("kind,a,kw", CASES)
def test_w_positive(kind, a, kw):
    st = Statistics(kind, a, **kw)
    y = np.logspace(-6, 3, 200).astype(np.longdouble)
    _, n1, _, _ = occupation_derivs(y, st)
    assert np.all(-n1 > 0)


@pytest.mark.parametrize("kind,a,kw", CASES)
@pytest.mark.parametrize("zeta,alpha", [(0.1, 0.5), (1.0, 2.0), (10.0, 0.1)])
def test_det_g_positive(kind, a, kw, zeta, alpha):
    st = Statistics(kind, a, **kw)
    g = to_float(phi_derivatives(st, zeta, alpha, order=2))
    det = g[(2, 0)] * g[(0, 2)] - g[(1, 1)] ** 2
    assert g[(0, 2)] > 0 and g[(2, 0)] > 0 and det > 0
