"""Digits actually achieved by the quadrature at working precisions 30/50/80 and in long double.

Reference: mpmath at 100 digits with step h = 1/256.  'digits achieved' is
-log10 |R/R_ref - 1| (capped at the reference precision).  Writes
data/precision_study.csv.
"""
import csv
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import mpmath as mp  # noqa: E402

from npbgeom.curvature import R_hat  # noqa: E402
from npbgeom.occupations import Statistics as S  # noqa: E402

mp.mp.dps = 110
sys.path.insert(0, HERE)
from precision_cases import CASES  # noqa: E402
QUICK = "--quick" in sys.argv
rows = []
for name, st, z, a in (CASES[:2] if QUICK else CASES):
    t0 = time.time()
    ref = R_hat(st, z, a, back="mp", dps=100, h=mp.mpf(1) / 256)
    tref = time.time() - t0
    for label, kw in (("long double", dict(back="ld")), ("30", dict(back="mp", dps=30)),
                      ("50", dict(back="mp", dps=50)), ("80", dict(back="mp", dps=80))):
        t0 = time.time()
        R = R_hat(st, z, a, **kw)
        dt = time.time() - t0
        rel = abs(mp.mpf(str(R)) / ref - 1) if label == "long double" else abs(R / ref - 1)
        dig = 100 if rel == 0 else min(100, float(-mp.log10(rel)))
        rows.append({"case": name, "working precision": label, "R_hat": mp.nstr(mp.mpf(str(R)) if label == "long double" else R, 20),
                     "rel. difference to 100-digit reference": mp.nstr(rel, 3), "digits achieved": f"{dig:.1f}",
                     "run time [s]": f"{dt:.2f}"})
        print(rows[-1], flush=True)
with open(os.path.join(ROOT, "data", "precision_study.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
