"""Numerical verification of every statement classified [N] in the Status-of-results table.

Writes data/numerical_verification.csv with columns
  statement | script | method | precision | parameter grid | points | run time [s] | result | pass
Each scan is a finite grid: a pass means the property holds at every grid point,
not that it holds for all parameters.
"""
from __future__ import annotations

import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from npbgeom import bec, virial as V  # noqa: E402
from npbgeom.curvature import R_hat  # noqa: E402
from npbgeom.occupations import Statistics as S, occupation_derivs  # noqa: E402

QUICK = "--quick" in sys.argv
rows = []


def record(stmt, method, precision, grid, npts, t0, result, ok):
    rows.append({"statement": stmt, "script": "validation/numerical_statements.py", "method": method,
                 "precision": precision, "parameter grid": grid, "points": npts,
                 "run time [s]": f"{time.time() - t0:.1f}", "result": result, "pass": "PASS" if ok else "FAIL"})
    print(f"[{'PASS' if ok else 'FAIL'}] {stmt}: {result}", flush=True)


def zt_grid(n_lo, n_hi):
    lo = np.logspace(-12, np.log10(0.5), n_lo)
    hi = 1 - np.logspace(np.log10(0.5), -10, n_hi)[1:]
    return np.concatenate([lo, hi])


# 1. single-species sign rule and monotonicity (Eq. sign-rule)
t0 = time.time()
zetas = [0, 0.1, 0.3, 1, 2, 3, 5, 10, 30]
zt = zt_grid(30 if QUICK else 80, 20 if QUICK else 60)
okFD = okBE = mono = True
n = 0
for z in zetas:
    alpha = -np.log(zt)
    for st, sgn in ((S("bg", 1), -1), (S("bg", -1), 1)):
        vals = np.array([float(R_hat(st, z, a)) for a in alpha])
        n += len(vals)
        if sgn < 0:
            okFD &= bool(np.all(vals < 0))
        else:
            okBE &= bool(np.all(vals > 0))
        mono &= bool(np.all(np.diff(vals) > 0))
record("R_FD < 0 and R_BE > 0 for 0 < zt < 1 (single species)", "DE quadrature, cancellation-free determinant",
       "long double (~18 digits)", f"zeta in {zetas}; zt in [1e-12, 1-1e-10] ({len(zt)} pts)", n, t0,
       f"FD<0: {okFD}; BE>0: {okBE}", okFD and okBE)
record("R_hat_FD and R_hat_BE increase monotonically with zt", "same grid, finite differences of the grid values",
       "long double", "as above", n, t0, f"monotonic: {mono}", mono)

# 2. degenerate FD spot checks (zt > 1)
t0 = time.time()
okd = True
res = []
for z in (0.1, 1, 10):
    vals = [float(R_hat(S("bg", 1), z, a, back="mp", dps=40)) for a in (-1, -3, -10, -30, -100)]
    okd &= all(v < 0 for v in vals) and all(abs(b) < abs(a) for a, b in zip(vals, vals[1:]))
    res.append(f"zeta={z}: " + ", ".join(f"{v:.3g}" for v in vals))
record("Degenerate FD (zt > 1): R < 0 and |R| decreasing", "DE quadrature with Fermi-momentum breakpoint, mpmath 40 digits",
       "40 digits", "zeta in {0.1,1,10}; (m-mu)/T in {-1,-3,-10,-30,-100}", 15, t0, "; ".join(res), okd)

# 3. Xi and r0: positive and decreasing on [1e-4, 1e4]
t0 = time.time()
zz = np.logspace(-4, 4, 161 if QUICK else 401)
xi = np.array([float(V.Xi(z)) for z in zz])
r0 = np.array([float(V.r0(z)) for z in zz])
ok = bool(np.all(xi > 0) and np.all(np.diff(xi) < 0) and np.all(r0 > 0) and np.all(np.diff(r0) < 0))
record("Xi > 0 and decreasing; r0 > 0 and decreasing", "closed forms (Bessel functions), mpmath 30 digits",
       "30 digits", f"zeta in [1e-4, 1e4], {len(zz)} log-spaced pts", 2 * len(zz), t0,
       f"min Xi = {xi.min():.6f}, max Xi = {xi.max():.6f}", ok)

# 4. Tsallis quantum branches keep the sign rule (z down to e^-1000)
t0 = time.time()
qs = [1.01, 1.05, 1.1, 1.15, 1.2, 1.24]
alphas = np.concatenate([np.logspace(-6, 0, 7 if QUICK else 13), np.logspace(0.3, 3, 8 if QUICK else 16)])
okq = True
n = 0
for q in qs:
    for z in (0.1, 1, 10):
        for a_, sgn in ((1, -1), (-1, 1)):
            st = S("tsallis", a_, q=q)
            vals = [float(R_hat(st, z, al)) for al in alphas]
            n += len(vals)
            okq &= all(sgn * v > 0 for v in vals)
record("Tsallis FD: R^chi < 0, Tsallis BE: R^chi > 0", "DE quadrature, cancellation-free dilation row",
       "long double", f"q in {qs}; zeta in {{0.1,1,10}}; (m-mu)/T in [1e-6, 1000] ({len(alphas)} pts)", n, t0,
       f"sign rule preserved: {okq}", okq)

# 5. Kaniadakis: classical and Fermi R < 0; Bose exactly one sign change
t0 = time.time()
ks = [0.01, 0.05, 0.1, 0.15, 0.2, 0.24]
alk = np.concatenate([np.logspace(-6, 0, 7 if QUICK else 13), np.logspace(0.3, 3, 8 if QUICK else 16)])
okc = okf = okb = True
n = 0
detail = []
for k in ks:
    for z in (0.1, 1, 10):
        for a_ in (0, 1):
            vals = [float(R_hat(S("kaniadakis", a_, kappa=k), z, al, method="A", back="ld")) for al in alk]
            n += len(vals)
            if a_ == 0:
                okc &= all(v < 0 for v in vals)
            else:
                okf &= all(v < 0 for v in vals)
        vals = [float(R_hat(S("kaniadakis", -1, kappa=k), z, al, method="A")) for al in alk]
        n += len(vals)
        ch = sum(1 for u, v in zip(vals, vals[1:]) if u * v < 0)
        okb &= ch == 1 and vals[0] > 0 and vals[-1] < 0
        if ch != 1:
            detail.append(f"kappa={k},zeta={z}: {ch} changes")
record("Classical Kaniadakis: R^chi < 0", "DE quadrature, plain determinant", "long double",
       f"kappa in {ks}; zeta in {{0.1,1,10}}; (m-mu)/T in [1e-6,1000]", n, t0, f"{okc}", okc)
record("Kaniadakis FD: R^chi < 0", "same", "long double", "same grid", n, t0, f"{okf}", okf)
record("Kaniadakis BE: exactly one sign change (R>0 for zt>zt*, R<0 below)", "same", "long double", "same grid",
       n, t0, "; ".join(detail) or "one change on every line", okb)

# 6. Lambda positive and increasing for classical Tsallis and Kaniadakis weights (pair argument)
t0 = time.time()
okL = True
for st in [S("tsallis", 0, q=q) for q in qs] + [S("kaniadakis", 0, kappa=k) for k in ks]:
    eps = np.logspace(-4, 4, 400).astype(np.longdouble)
    y = eps                                   # mu = 0, beta = 1
    n0, n1, n2, _ = occupation_derivs(y, st)
    # w = -n', d ln w/dy = n''/n'
    Lam = -eps * n2 / n1
    okL &= bool(np.all(Lam > 0) and np.all(np.diff(Lam) > 0))
record("Lambda(eps) = -eps dln w/dy > 0 and increasing (classical Tsallis, Kaniadakis)",
       "closed-form derivatives on an energy grid", "long double",
       f"q in {qs}, kappa in {ks}, eps/T in [1e-4, 1e4] (400 pts)", 12 * 400, t0, f"{okL}", okL)

# 7. Upsilon/(2 Xi) bounds
t0 = time.time()
zz = np.logspace(-3, 4, 141)
rat = np.array([float(V.Upsilon(z) / (2 * V.Xi(z))) for z in zz])
okr = bool(rat.min() >= 1 - 1e-9 and rat.max() < 1.114)
record("1 <= Upsilon/(2 Xi) < 1.114", "cumulants (mpmath differentiation) and closed form Xi", "30 digits",
       "zeta in [1e-3, 1e4], 141 pts", len(zz), t0, f"min {rat.min():.6f}, max {rat.max():.6f}", okr)

# 8. Gamma_B from the closed form vs extrapolation of the numerical curvature
t0 = time.time()
worst = 0.0
for z in ([0.01, 0.1, 1, 10, 30] if not QUICK else [0.1, 1, 10]):
    mp.mp.dps = 60   # the 3x3 fit needs the working precision of the data
    G = bec.Gamma_B(z, dps=60)
    a = [mp.mpf(10) ** -24, 4 * mp.mpf(10) ** -24, 16 * mp.mpf(10) ** -24]
    f = [R_hat(bec.BE, z, x, back="mp", dps=60) * mp.sqrt(x) for x in a]
    # f = G + c sqrt(a) + d a : solve the 3x3 system
    M = mp.matrix([[1, mp.sqrt(x), x] for x in a])
    sol = mp.lu_solve(M, mp.matrix(f))
    worst = max(worst, float(abs(sol[0] / G - 1)))
record("Eq. (GammaB) agrees with fits of the numerical curvature", "3-term fit G + c alpha^1/2 + d alpha at "
       "alpha = 1e-24, 4e-24, 1.6e-23; mpmath 60 digits", "60 digits", "zeta in {0.01,0.1,1,10,30}", 15, t0,
       f"max relative difference {worst:.2e}", worst < 1e-12)

out = os.path.join(ROOT, "data", "numerical_verification.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"wrote {os.path.relpath(out, ROOT)}")
