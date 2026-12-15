"""Symbolic checks (sympy): curvature convention, virial identity, rigidity examples."""
import sympy as sp

from npbgeom import flatness_rigidity as F, virial as V


def test_eqR_equals_christoffel_generic():
    assert F.check_convention_generic() == 0


def test_virial_identity():
    assert V.symbolic_check_R0() == 0


def test_flat_examples():
    res = F.check_flat_examples(dps=50)
    for k in ("MJ", "classical Tsallis q=6/5", "escort q=6/5", "two-level FD (flat, no homothety)"):
        assert all(abs(v) < 1e-40 for v in res[k]), k
    for k in res:
        if "non-zero expected" in k:
            assert all(abs(v) > 1e-3 for v in res[k]), k


def test_rigidity_first_order():
    for n in (0, 1, 2):
        dR, _ = F.first_order_deltaR(n)
        assert abs(dR) < 1e-30
    dR, pred = F.first_order_deltaR(3)
    assert abs(dR / pred - 1) < 1e-30
    dR4, _ = F.first_order_deltaR(4)
    assert abs(dR4) > 1e-3


def test_first_order_expansions():
    r = F.tsallis_kaniadakis_first_order()
    assert all(v == 0 for v in r.values())


def test_second_order_tsallis_cancels():
    r = F.second_order_tsallis_cancellation()
    assert abs(r["consistent O(eps^2)"]) < 1e-9
    assert abs(r["truncated O(eps)"]) > 1e-3


def test_vdw_dilute_curvature():
    from npbgeom.virial import vdw_dilute_R0
    assert vdw_dilute_R0() == 0
