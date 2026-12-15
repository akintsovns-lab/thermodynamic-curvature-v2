"""Agreement of the two curvature calculations (revised package).

Method A: determinant formula, Eq. (R).  Method B: Christoffel symbols ->
Riemann -> Ricci scalar from the metric g = Hess(phi), using fourth derivatives.
Both at 40 working digits with the default DE step.  The acceptance criterion of
tests/test_curvature.py::test_methods_A_B_agree is the mixed absolute/relative
tolerance |R_A - R_B| <= 1e-25 max(1, |R_A|).  The absolute difference is
reported for every point, the relative difference only where R_A != 0.
Writes data/methods_AB_agreement.csv.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import mpmath as mp  # noqa: E402

from npbgeom.curvature import R_hat  # noqa: E402
from npbgeom.occupations import Statistics as S  # noqa: E402

FD, BE = S("bg", 1), S("bg", -1)
POINTS = [(FD, 1, 1), (BE, 1, 0.1), (FD, 0.1, -3), (S("tsallis", 1, q=1.1), 1, 2),
          (S("kaniadakis", -1, kappa=0.15), 1, 0.5), (S("kaniadakis", 0, kappa=0.2), 10, 12)]
rows = []
for st, z, a in POINTS:
    RA = R_hat(st, z, a, method="A", back="mp", dps=40)
    RB = R_hat(st, z, a, method="B", back="mp", dps=40)
    d = abs(RA - RB)
    tol = mp.mpf(10) ** -25 * max(1, abs(RA))
    rows.append({"statistics": st.label(), "zeta": z, "(m-mu)/T": a, "R_hat (A)": mp.nstr(RA, 30),
                 "R_hat (B)": mp.nstr(RB, 30), "abs. difference": mp.nstr(d, 3),
                 "rel. difference": mp.nstr(d / abs(RA), 3) if RA != 0 else "n/a (R_A = 0)",
                 "tolerance 1e-25 max(1,|R_A|)": mp.nstr(tol, 3), "pass": "PASS" if d <= tol else "FAIL"})
    print(rows[-1], flush=True)
with open(os.path.join(ROOT, "data", "methods_AB_agreement.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
