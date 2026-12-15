"""Domain checks: automatic rejection of parameters for which the moments diverge.

Manuscript Eq. (existence): all derivatives of phi up to third order exist at
interior points iff kappa < 1/(D+1) and q - 1 < 1/(D+1)  (D = 3: kappa < 1/4,
q < 5/4).  For the escort weight n^q the tail exponent is q/(q-1) and the
condition reads q/(q-1) > D + 1, i.e. q < 1 + 1/D.

The same bound covers the fourth derivatives used by the independent
Christoffel computation (see tail_ok).  No momentum cutoff is ever imposed.
"""
from __future__ import annotations


class DomainError(ValueError):
    """Raised for parameters outside the existence domain of the geometry."""


def check_q(q, escort=False, D=3):
    if not q > 1:
        raise DomainError(f"Tsallis index must satisfy q > 1 (got {q})")
    if escort:
        if not q < 1 + 1.0 / D:
            raise DomainError(f"escort weight needs q < 1 + 1/D = {1 + 1.0/D} (got {q})")
    else:
        if not (q - 1) < 1.0 / (D + 1):
            raise DomainError(f"metric diverges: need q - 1 < 1/(D+1) = {1.0/(D+1)} (got q = {q})")


def check_kappa(kappa, D=3):
    if not kappa > 0:
        raise DomainError(f"Kaniadakis index must satisfy kappa > 0 (got {kappa})")
    if not kappa < 1.0 / (D + 1):
        raise DomainError(f"metric diverges: need kappa < 1/(D+1) = {1.0/(D+1)} (got {kappa})")


def tail_ok(tau, order, D=3):
    """True if derivatives of phi up to the given order converge for n ~ y^-tau.

    phi_{beta^i gamma^j} ~ int^inf dp p^{D-1} eps^i y^{-tau-(i+j-1)} ~ p^{D-tau-j}
    (for i+j >= 1); the slowest is j = 0, which needs tau > D + 1 for every order.
    Hence the condition does not depend on the order (as stated in the paper for
    orders <= 3; it holds for order 4 as well).
    """
    return tau > D + 1


def check_state(stat, zeta, gamma):
    """Reject states outside the normal phase / outside the support.

    Bose gases: beta m + gamma > 0 (normal phase, zt < 1).
    Tsallis gases: 1 + (q-1)(beta m + gamma) > 0 so that e_q(-y) has a positive
    bracket for all momenta.
    """
    alpha = zeta + gamma
    if stat.a == -1 and not alpha > 0:
        raise DomainError(f"Bose gas outside the normal phase: (m-mu)/T = {alpha} <= 0")
    if stat.kind in ("tsallis", "escort") and not 1 + (stat.q - 1) * alpha > 0:
        raise DomainError("Tsallis bracket 1+(q-1)(beta m+gamma) must be positive")
    if zeta < 0:
        raise DomainError("mass must be non-negative")
