"""Convergence of the reference values used in validation/precision_study.py.

The reference is R_hat at 100 working digits with DE step h = 1/256 and the
default t-ranges.  For every case of the precision study it is recomputed
  (i)   with the step doubled, h = 1/128 (quadrature refinement),
  (ii)  with all t-ranges extended by 1 (end and tail contributions),
  (iii) at 120 working digits (working precision),
and the relative changes are recorded.  The largest change bounds, empirically,
the uncertainty of the reference; it is not a rigorous error bound.
Writes data/reference_convergence.csv.
"""
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

import npbgeom.moments as M  # noqa: E402
from npbgeom.curvature import R_hat  # noqa: E402
from precision_cases import CASES  # noqa: E402

mp.mp.dps = 130
rows = []
H = mp.mpf(1) / 256
for name, st, z, a in CASES:
    t0 = time.time()
    ref = R_hat(st, z, a, back="mp", dps=100, h=H)
    var = {}
    var["h = 1/128"] = R_hat(st, z, a, back="mp", dps=100, h=2 * H)
    M.T_EXTRA = 1.0
    try:
        var["t-ranges + 1"] = R_hat(st, z, a, back="mp", dps=100, h=H)
    finally:
        M.T_EXTRA = 0.0
    var["120 digits"] = R_hat(st, z, a, back="mp", dps=120, h=H)
    worst = 0
    for k, v in var.items():
        rel = abs(v / ref - 1)
        worst = max(worst, rel)
        rows.append({"case": name, "variant": k, "R_hat (variant)": mp.nstr(v, 25),
                     "R_hat (reference)": mp.nstr(ref, 25), "rel. change": mp.nstr(rel, 3)})
    print(f"{name}: largest relative change {mp.nstr(worst, 3)} ({time.time() - t0:.1f} s)", flush=True)
with open(os.path.join(ROOT, "data", "reference_convergence.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
