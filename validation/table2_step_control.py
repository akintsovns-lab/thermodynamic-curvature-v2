"""Control for the Table 2 entry check: does the quadrature step enter the curvature?

R_hat of the Kaniadakis Bose gas (kappa = 0.10, zeta = 1) at zt = 0.0919 is evaluated at
30 working digits with the double-exponential steps h = 1/2, 1/4 and the default step, with
curvature method A (Eq. (9)) and, at the default step, also method B (Christoffel -> Ricci).
Coarse steps must change R_hat; at the default step methods A and B must agree.
Prints its results; run it with output redirected to a log (not part of run_all.py).
"""
import os, sys, time, platform
import mpmath as mp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from npbgeom.occupations import Statistics  # noqa: E402
from npbgeom.curvature import R_hat  # noqa: E402

t0 = time.time()
mp.mp.dps = 40
st = Statistics("kaniadakis", -1, kappa=mp.mpf(1) / 10)
x = mp.log(mp.mpf("0.0919"))
vals = {}
for label, h in (("h = 1/2", mp.mpf(1) / 2), ("h = 1/4", mp.mpf(1) / 4), ("default h", None)):
    vals[label] = R_hat(st, mp.mpf(1), -x, back="mp", dps=30, h=h, method="A")
    print(f"R_hat(zt = 0.0919), 30 digits, method A, {label}: {mp.nstr(vals[label], 12)}")
RB = R_hat(st, mp.mpf(1), -x, back="mp", dps=30, method="B")
print(f"R_hat(zt = 0.0919), 30 digits, method B, default h: {mp.nstr(RB, 12)}")
print(f"|A - B| at default h: {mp.nstr(abs(vals['default h'] - RB), 3)}")
print(f"change of R_hat from default h: h = 1/2: {mp.nstr(vals['h = 1/2'] - vals['default h'], 3)}; "
      f"h = 1/4: {mp.nstr(vals['h = 1/4'] - vals['default h'], 3)}")
print(f"python {platform.python_version()}, mpmath {mp.__version__}; total {time.time() - t0:.1f} s")
