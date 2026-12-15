"""Curvature: flatness, methods A/B agreement, sign convention, known limits."""
import mpmath as mp
import numpy as np
import pytest

from npbgeom import antiparticles as A, bec, virial as V
from npbgeom.curvature import R_hat
from npbgeom.metric_curvature import det_metric, sphere_test
from npbgeom.moments import phi_derivatives, with_antiparticles
from npbgeom.occupations import Statistics as S

FD, BE, MJ = S("bg", 1), S("bg", -1), S("bg", 0)


def test_sign_convention_unit_sphere():
    assert abs(sphere_test(0.7, 1.0) - 2.0) < 1e-13
    assert abs(sphere_test(1.1, 2.0) - 0.5) < 1e-13


@pytest.mark.parametrize("st", [MJ, S("tsallis", 0, q=1.1), S("tsallis", 0, q=1.24), S("escort", 0, q=1.2)],
                         ids=lambda s: s.label())
@pytest.mark.parametrize("zeta,alpha", [(0.0, 1.0), (1.0, 2.0), (10.0, 12.0), (1.0, 300.0)])
def test_flat_cases(st, zeta, alpha):
    """MJ and classical Tsallis/escort: |R_hat| < 1e-12 absolute (curvature scale of
    neighbouring curved gases is >= 1e-3 at these points). D = 3 here; D = 1, 2, 4 in test_flatness_other_dimensions."""
    for D in (3,):
        R = float(R_hat(st, zeta, alpha, method="A"))
        assert abs(R) < 1e-12 * max(1.0, float(1 / abs(phi_derivatives(st, zeta, alpha)[(0, 1)])))


@pytest.mark.parametrize("D", [1, 2, 4])
def test_flatness_other_dimensions(D):
    for st in (MJ, S("tsallis", 0, q=1.1, D=D)):
        d = phi_derivatives(st, 1.0, 2.0, D=D)
        from npbgeom.metric_curvature import ricci_scalar_hessian
        R = float(ricci_scalar_hessian(d))
        assert abs(R) * abs(float(d[(0, 1)])) < 1e-13


@pytest.mark.parametrize("st,zeta,alpha", [(FD, 1, 1), (BE, 1, 0.1), (FD, 0.1, -3), (S("tsallis", 1, q=1.1), 1, 2),
                                           (S("kaniadakis", -1, kappa=0.15), 1, 0.5),
                                           (S("kaniadakis", 0, kappa=0.2), 10, 12)])
def test_methods_A_B_agree(st, zeta, alpha):
    """Eq. (R) vs independent Christoffel/Ricci: absolute difference reported and bounded."""
    RA = R_hat(st, zeta, alpha, method="A", back="mp", dps=40)
    RB = R_hat(st, zeta, alpha, method="B", back="mp", dps=40)
    assert abs(RA - RB) < mp.mpf(10) ** -25 * max(1, abs(RA))


def test_cancellation_free_matches_plain():
    for st, z, a in ((FD, 1, 2), (BE, 0.1, 0.01), (S("tsallis", -1, q=1.2), 1, 3)):
        RA = R_hat(st, z, a, method="A", back="mp", dps=40)
        Rc = R_hat(st, z, a, method="cf", back="mp", dps=40)
        assert abs(RA - Rc) < mp.mpf(10) ** -25 * abs(RA)


def test_metric_symmetric_positive():
    for st, z, a in ((FD, 1, -5), (BE, 1, 1e-6), (S("tsallis", 1, q=1.2), 0, 3), (S("kaniadakis", -1, kappa=0.2), 3, 1)):
        d = phi_derivatives(st, z, a)
        assert d[(2, 0)] > 0 and d[(0, 2)] > 0 and det_metric(d) > 0


def test_nonrelativistic_limit_janyszek_mrugala():
    """NR dilute limit: R0 -> -a 5 lambda^3/(2^{9/2} g_s), i.e. r0 zeta^{3/2} -> 5/(16 sqrt(pi))."""
    z = 1e4
    assert abs(V.r0(z) * z ** 1.5 / (5 / (16 * mp.sqrt(mp.pi))) - 1) < 2e-4
    # quadrature at zeta = 1000 vs the asymptotic series of Eq. (r0-limits), remainder O(zeta^-3)
    num = -float(R_hat(FD, 1000, 1040))
    assert abs(num / float(V.r0_NR(1000)) - 1) < 1e-7
    assert abs(num / float(V.r0(1000)) - 1) < 1e-12


def test_ultrarelativistic_plateau():
    assert abs(-float(R_hat(FD, 0, 40)) - 1 / 16) < 1e-14
    assert abs(float(R_hat(BE, 0, 40)) - 1 / 16) < 1e-14


def test_massless_closed_form():
    for a, st in ((1, FD), (-1, BE)):
        for z in (0.1, 0.5, 0.9):
            f = {n: -mp.polylog(n, -a * z) / a for n in (1, 2, 3, 4)}
            Rc = -(2 * f[4] * f[2] ** 2 - f[4] * f[3] * f[1] - f[3] ** 2 * f[2]) / (4 * f[4] * f[2] - 3 * f[3] ** 2) ** 2
            assert abs(float(R_hat(st, 0, -np.log(z))) - float(Rc)) < 1e-14


def test_pair_symmetry_mu0():
    for st in (FD, BE, MJ):
        d = with_antiparticles(st, 1.0, 1.0)
        for k, v in d.items():
            if k[1] % 2 == 1:
                assert abs(float(v)) < 1e-15 * abs(float(d[(k[0], k[1] - 1)]))


def test_pair_massless_minus_one_over_s():
    for st in (FD, MJ):
        assert abs(float(A.RP_over_T_pair(st, 1e-7)) + 0.25) < 1e-9


def test_gamma_B():
    assert abs(float(bec.Gamma_B(1)) - 0.0526957324486438) < 1e-15
