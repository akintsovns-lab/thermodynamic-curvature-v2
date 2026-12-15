"""Recompute every closed-form constant and quoted number of the manuscript.

Writes data/numbers_recomputed.csv and data/discrepancy_report.csv.
A value 'agrees' if the recomputed number, rounded to the number of significant
digits printed in the manuscript, equals the printed number (or, for values the
manuscript gives as approximate, '~', if it lies within the stated rounding).
"""
from __future__ import annotations

import csv
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import mpmath as mp  # noqa: E402

from npbgeom import antiparticles as A  # noqa: E402
from npbgeom import bec, deformed as Df, virial as V  # noqa: E402
from npbgeom.curvature import R_hat  # noqa: E402
from npbgeom.occupations import Statistics as S  # noqa: E402

mp.mp.dps = 30
FD, BE, MJ = S("bg", 1), S("bg", -1), S("bg", 0)
rows = []


def sig_round(x, s):
    if x == 0:
        return 0.0
    return round(x, s - 1 - int(math.floor(math.log10(abs(x)))))


def add(id_, loc, qty, printed, value, method, approx=False, sig=None, note=""):
    value = float(value)
    p = float(printed)
    if sig is None:
        # significant digits of the printed number
        txt = str(printed).lstrip("-").replace(".", "").lstrip("0")
        sig = max(len(txt.rstrip("0")) if "." not in str(printed) else len(txt), 1)
    agrees = sig_round(value, sig) == sig_round(p, sig)
    if approx and not agrees:
        agrees = abs(value - p) <= 0.5 * 10 ** (math.floor(math.log10(abs(p))) - sig + 1) * 1.0001
    rows.append(dict(id=id_, location=loc, quantity=qty, manuscript_value=printed,
                     recomputed_value=f"{value:.10g}", abs_diff=f"{abs(value - p):.3g}",
                     rel_diff=f"{abs(value - p) / abs(p):.3g}" if p != 0 else "",
                     agrees_to_printed_digits="Y" if agrees else "N", method=method, note=note))


t0 = time.time()
# ---------------------------------------------------------------- Table 1
zs = [0, 0.1, 0.5, 1, 2, 4, 8]
r0p = ["0.0625", "0.06191", "0.05348", "0.04189", "0.02692", "0.01407", "0.00623"]
Xip = ["1", "0.9954", "0.9381", "0.8717", "0.7969", "0.7359", "0.6931"]
for z, rp, xp in zip(zs, r0p, Xip):
    add(f"T1-r0-{z}", "Table 1", f"r0(zeta={z})", rp, V.r0(z), "closed form Eq. (R0-quantum)",
        sig=len(rp.replace("0.", "").lstrip("0")))
    num = -float(R_hat(FD, z, 40 + z))  # zt = e^-40: dilute limit, cancellation-free row
    add(f"T1-r0num-{z}", "Table 1", f"r0(zeta={z}) from quadrature at zt=e^-40", rp, num,
        "quadrature, cancellation-free determinant", sig=len(rp.replace("0.", "").lstrip("0")))
    if z > 0:
        add(f"T1-Xi-{z}", "Table 1", f"Xi(zeta={z})", xp, V.Xi(z), "closed form Eq. (Xi)", sig=4)
add("Xi-UR", "Sec 4.1", "Xi(0)", "1", V.Xi(1e-8), "closed form", sig=6)
add("Xi-NR", "Sec 4.1", "Xi(inf)=5/8", "0.625", V.Xi(1e5), "closed form at zeta=1e5", sig=3)
add("r0-UR", "Eq. r0-limits", "r0(0)=1/16", "0.0625", V.r0(1e-6), "closed form", sig=5)
add("r0-NR-asym", "Eq. r0-limits", "r0(zeta=200)/NR asymptote", "1", V.r0(200) / V.r0_NR(200),
    "closed form vs asymptote", sig=5, note="remainder O(zeta^-3)")
add("r0-UR-asym", "Eq. r0-limits", "r0(0.01)/[(1-zeta^2)/16]", "1", V.r0(0.01) / V.r0_UR(0.01),
    "closed form vs asymptote", sig=5, note="remainder O(zeta^4 ln zeta)")
# ---------------------------------------------------------------- B2 limits
add("B2-UR", "Sec 4.1", "B2 g T^3/(a pi^2) UR = 1/16", "0.0625", V.B2_reduced(1e-6, 1) / mp.pi ** 2,
    "Eq. (B2)", sig=5)
lam3 = lambda z: (2 * mp.pi / z) ** 1.5  # lambda^3 T^3
add("B2-NR", "Sec 4.1", "B2 g/(a lambda^3) NR = 2^-5/2", f"{2**-2.5:.6f}", V.B2_reduced(1e4, 1) / lam3(1e4),
    "Eq. (B2) at zeta=1e4", sig=3)
add("R0-ideal-UR", "Sec 4.1", "R0/B2 = -(nu1+1)/2, nu1=3", "-2", V.power_law_R0_ratio(3, 3), "formula", sig=6)
add("R0-ideal-NR", "Sec 4.1", "R0/B2, nu1=3/2", "-1.25", V.power_law_R0_ratio(1.5, 1.5), "formula", sig=6)
add("R0-HS", "Sec 4.1", "hard spheres R0/B2", "1", V.power_law_R0_ratio(1.5, 0), "formula", sig=6)
# ---------------------------------------------------------------- massless
add("massless-dilute", "Eq. R-massless", "-R_hat(m=0, z->0)/a = 1/16", "0.0625",
    -float(R_hat(FD, 0, 40)), "quadrature", sig=5)
# ---------------------------------------------------------------- BEC
GB1 = bec.Gamma_B(1, dps=40)
add("GammaB-1", "Sec 4.3", "Gamma_B(1)", "0.052696", GB1, "Eq. (GammaB), 40 digits", sig=5)
add("NRcoef", "Sec 4.3", "zeta(3/2)/(10 sqrt(pi) zeta(5/2))", "0.10987", bec.NR_coefficient(), "closed form", sig=5)
add("logcoef", "Eq. RBE-massless", "massless log coefficient", "0.16755", bec.massless_log_coefficient(),
    "closed form", sig=5)
lexp = bec.local_exponent(1, 1e-14, 1e-13)
add("local-exp", "Sec 4.3", "local exponent at zeta=1 (alpha in [1e-14,1e-13])", "0.5000001", lexp,
    "quadrature", sig=7, note="value depends on the alpha window used for the fit")
for z, thr in ((1, "1e-2"), (0.1, "5e-6")):
    th = bec.validity_threshold(z, amin=1e-12, amax=1.0, n=1201)
    add(f"BEC-10pct-{z}", "Sec 4.3", f"alpha below which law holds to 10% (zeta={z})", thr, th,
        "log grid 1e-12..1, 1201 points; criterion |law/R-1|<0.1", approx=True, sig=1)
small, large = bec.Gamma_B_limits()
add("GB-small", "App A.2", "Gamma_B zeta^1.5 at zeta=1e-3 vs limit", f"{float(small):.6f}",
    bec.Gamma_B(1e-3) * mp.mpf(1e-3) ** 1.5, "Eq. (GammaB)", sig=2, note="approach to the limit")
add("GB-large", "App A.2", "Gamma_B zeta^1.5 at zeta=1e4 vs NR limit", f"{float(large):.6f}",
    bec.Gamma_B(1e4) * mp.mpf(1e4) ** 1.5, "Eq. (GammaB)", sig=4)
# pion gas (g=3, m=138 MeV)
for T, mu, pr in ((150, 0, "0.84"), (138, 134, "5.2"), (138, 137, "11")):
    t = A.physical_table(BE, 3, 138, T, mu, pair=False)
    add(f"pion-{T}-{mu}", "Sec 4.3", f"pion R (T={T}, mu={mu} MeV) [fm^3]", pr, A.R_fm3(t), "quadrature",
        sig=len(pr.replace(".", "").lstrip("0")))
from npbgeom.moments import phi_derivatives  # noqa: E402
dpi = phi_derivatives(BE, 138 / 150, 138 / 150)
rho = -3 / (2 * mp.pi ** 2) * 150 ** 3 * mp.mpf(str(dpi[(0, 1)])) / A.HBARC ** 3
tpi = A.physical_table(BE, 3, 138, 150, 0, pair=False)
add("pion-Rrho", "Sec 4.3", "R rho (volume per pion fraction)", "0.1", A.R_fm3(tpi) * rho, "quadrature", sig=1,
    approx=True)
G = float(bec.Gamma_B(1))
al10 = bec.validity_threshold(1, amin=1e-12, amax=1.0, n=1201)
add("pion-1.4MeV", "Sec 4.3", "m-mu below which sqrt law holds to 10% at T=138 MeV [MeV]", "1.4",
    al10 * 138, "from the 10% threshold at zeta=1", sig=2, approx=True)
# ---------------------------------------------------------------- antiparticles
for z, mu in ((1, 0), (1, 0.7), (5, 0.3)):
    add(f"MJpm-{z}-{mu}", "Eq. R-MJpm", f"R_MJpm closed vs quadrature (zeta={z},mu/T={mu})",
        f"{float(A.R_MJ_pm_closed(z, mu)):.12g}", A.R_hat_pair(MJ, z, mu), "quadrature vs Eq. (R-MJpm)", sig=10)
z = 40
M0 = mp.quad(lambda p: p ** 2 * mp.exp(-mp.sqrt(p * p + z * z)), [0, 1, 10, mp.inf])
add("MJpm-heavy", "Sec 4.4", "R rho_pm (m/T)^2 at zeta=40, mu=0 -> -3/2", "-1.5",
    A.R_hat_pair(MJ, z, 0) * 2 * M0 * z ** 2, "quadrature", sig=2, approx=True)
mv = A.massless_pair_values()
for nm, st in (("FD", FD), ("MJ", MJ), ("BE", BE)):
    add(f"pair-m0-{nm}", "Sec 4.4", f"massless pair R_hat ({nm})", f"{float(mv[nm]):.10f}",
        A.R_hat_pair(st, 1e-7 if nm != "BE" else 1e-5, 0), "quadrature at zeta->0", sig=4)
    add(f"pair-RP-{nm}", "Eq. R-massless-pm", f"R P/T massless pair ({nm})", "-0.25",
        A.RP_over_T_pair(st, 1e-7 if nm != "BE" else 1e-5), "quadrature", sig=3)
tN = A.physical_table(MJ, 4, 938, 150, 0, pair=True)
add("NNbar", "Sec 4.4", "MJ nucleon-antinucleon R [fm^3]", "-3.7", A.R_fm3(tN), "quadrature", sig=2)
tp = A.neutral_table(BE, 3, 138, 150, 0)
add("NNbar+pi", "Sec 4.4", "with neutral Bose pions R [fm^3]", "3.6", A.R_fm3(A.add_tables(tN, tp)),
    "quadrature", sig=2)
for z, pr in ((0.1, "0.955"), (1, "0.849"), (10, "0.575")):
    add(f"mustar-{z}", "Sec 4.4", f"mu*/m (zeta={z})", pr, A.mu_star(z), "bisection", sig=3)
for z, pr, nm in ((1, "0.955", "4.5% reduction"), (0.1, "0.1667", "factor ~6")):
    ratio = A.R_hat_pair_alpha(BE, z, 1e-13) / R_hat(BE, z, 1e-13)
    add(f"pair-amp-{z}", "Sec 4.4", f"pair/single BEC amplitude ratio (zeta={z}) [{nm}]", pr, ratio,
        "quadrature at alpha=1e-13", sig=2 if z == 1 else 1, approx=True)
# ---------------------------------------------------------------- Tsallis
q105 = S("tsallis", 1, q=1.05)
add("ts-FD-1.05", "Sec 5.1", "Tsallis FD R_hat (q=1.05, zeta=1, alpha=1)", "-0.0179", R_hat(q105, 1, 1),
    "quadrature", sig=3)
add("BG-FD-1-1", "Sec 5.1", "BG FD R_hat (zeta=1, alpha=1)", "-0.0362", R_hat(FD, 1, 1), "quadrature", sig=3)
add("C-1.2", "Sec 5.1", "C(1.2)=16/21", f"{16/21:.12f}", Df.C_q(mp.mpf(6) / 5), "closed form", sig=12)
for g_ in (1e3, 1e4):
    add(f"C-check-{int(g_)}", "Sec 5.1", f"-a R_hat gbar^4, FD branch a=+1, at gamma={g_:g}, m=0, q=1.2", f"{16/21:.12f}",
        Df.tsallis_dilute_check(1.2, g_), "quadrature (cancellation-free)", sig=10)
for q, pr in ((1.01, "0.055"), (1.1, "0.015"), (1.2, "0.0012")):
    add(f"plateau-{q}", "Sec 5.1", f"massless plateau C/tau^4 (q={q})", pr, Df.massless_plateau(q), "closed form",
        sig=2)
add("plateau-exp", "Sec 5.1", "16 C/tau^4 at q=1.001 vs 1-12(q-1)=0.988", "0.988",
    16 * Df.massless_plateau(1.001), "closed form", sig=3, approx=True)
for q, pr in ((1.1, "4"), (1.2, "50")):
    add(f"plateau-factor-{q}", "Sec 5.1", f"(1/16)/plateau (q={q})", pr, 1 / 16 / Df.massless_plateau(q),
        "closed form", sig=1, approx=True, note="manuscript: 'about'")
for q, pr in ((1.1, "2.4"), (1.2, "8")):
    add(f"esc-factor-{q}", "Sec 5.1", f"(1/16)/escort plateau (q={q})", pr,
        1 / 16 / Df.massless_plateau(q, escort=True), "closed form", sig=len(pr.replace(".", "")), approx=True,
        note="manuscript: 'about'")
for g_ in (1e3, 1e4):
    add(f"Ce-check-{int(g_)}", "Sec 5.1", f"escort -a R_hat gbar^3, FD branch a=+1, at gamma={g_:g}, m=0, q=1.2",
        f"{float(Df.C_escort(1.2)):.12f}", Df.tsallis_dilute_check(1.2, g_, escort=True, back="mp", dps=80),
        "quadrature, plain determinant, 80 digits", sig=10)
# ---------------------------------------------------------------- Kaniadakis
add("Ups-1", "Sec 5.2", "Upsilon(1)", "1.8773", V.Upsilon(1), "cumulants", sig=5)
add("Ups-UR", "Sec 5.2", "Upsilon(0)", "2", V.Upsilon(1e-5), "cumulants", sig=4)
add("Ups-NR", "Sec 5.2", "Upsilon(inf)=5/4", "1.25", V.Upsilon(1e5), "cumulants", sig=3)
rel = R_hat(S("kaniadakis", 0, kappa=1e-4), 1, 0.5, back="mp", dps=40) / Df.R_kappa_leading(1e-4, 1, 0.5) - 1
add("Rkappa-dev", "App B", "relative deviation from Eq. (Rkappa), zeta=1, kappa=1e-4, alpha=0.5", "2e-7",
    abs(rel), "quadrature, 40 digits", sig=1, approx=True, note="alpha not specified in the manuscript; 1.5e-7, 1.8e-7, 2.5e-7, 4.5e-7 at alpha = 0.25, 0.5, 1, 2")
for k in (0.1, 0.2):
    add(f"Kdil-{k}", "Eq. Rkappa-dilute", f"R_hat/(-K gamma^(1/k-6)) at gamma=1e4 (kappa={k})", "1",
        Df.kaniadakis_dilute_check(k, 1e4), "quadrature, 40 digits", sig=6, note="agrees to better than 1e-6")
mx = max(Df.crossover_ratio(z) for z in [10 ** (x / 20) for x in range(-60, 81)])
add("ratio-max", "Eq. crossover", "max Upsilon/(2 Xi) over zeta in [1e-3,1e4] (< 1.114)", "1.113", mx,
    "closed forms", sig=4, note="manuscript states the bound '< 1.114'; the maximum is 1.1131")
# Table 2
ks = [0.01, 0.05, 0.10, 0.15, 0.20, 0.24]
tab = {0.1: ["0.00145", "0.0345", "0.1331", "0.2947", "0.5162", "0.7202"],
       1: ["0.00100", "0.0238", "0.0920", "0.2059", "0.3723", "0.5487"],
       10: ["0.00066", "0.0153", "0.0573", "0.1259", "0.2313", "0.3740"]}
zstar = {}
for z, vals in tab.items():
    for k, pr in zip(ks, vals):
        zt = Df.zt_star(k, z)
        zstar[(z, k)] = zt
        sig = len(pr.replace("0.", "", 1).lstrip("0"))
        add(f"T2-{z}-{k}", "Table 2", f"zt* (zeta={z}, kappa={k})", pr, zt, "bisection, quadrature", sig=sig)
add("zt*/k2", "Sec 5.3", "zt*/kappa^2 at kappa=0.01, zeta=1", "10.04", zstar[(1, 0.01)] / 1e-4, "bisection", sig=4)
lead = Df.crossover_ratio(1) * 4 * mp.besselk(2, 1) / (mp.e * mp.besselk(2, 2))
add("zt*-lead", "Sec 5.3", "leading-order zt*/kappa^2 at zeta=1", "10.15", lead, "Eq. (crossover)", sig=4)
add("z*-0.2", "Sec 5.3", "z* = zt* e^zeta (kappa=0.2, zeta=1)", "1.01", zstar[(1, 0.2)] * mp.e, "bisection", sig=3)

out = os.path.join(ROOT, "data", "numbers_recomputed.csv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
bad = [r for r in rows if r["agrees_to_printed_digits"] != "Y"]
print(f"{len(rows)} values recomputed in {time.time() - t0:.1f} s; {len(bad)} not agreeing to printed digits")
for r in bad:
    print("  ", r["id"], r["quantity"], r["manuscript_value"], r["recomputed_value"])
