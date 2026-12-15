"""High-precision re-determination of one Table 2 entry: zt* at zeta = 1, kappa = 0.10.

zt* = exp(-alpha*) is the activity (Eq. (1), zt = exp((mu - m)/T)) at which the reduced
curvature R_hat (Eqs. (9)-(10)) of the Kaniadakis Bose gas (Eq. (3), sigma = kappa,
a = -1) changes sign.  The root is located by bisection in x = ln zt with mpmath
arithmetic.  Stopping criterion: bracket width |b - a| < 1e-20 (absolute, in ln zt).
The calculation is repeated with
  * working precision 30 and 50 digits,
  * the default double-exponential step h and h/2 (quadrature convergence),
  * curvature method A (determinant, Eq. (9)) and method B (Christoffel -> Ricci),
and the curvature residual at each root is reported with both methods.
Output: data/table2_entry_check.csv
"""
import csv, os, sys, time, platform
import mpmath as mp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from npbgeom.occupations import Statistics  # noqa: E402
from npbgeom.curvature import R_hat  # noqa: E402

KAPPA, ZETA = mp.mpf(1) / 10, mp.mpf(1)
QUICK = "--quick" in sys.argv
rows = []


def root(dps, h, method):
    mp.mp.dps = dps + 10
    st = Statistics("kaniadakis", -1, kappa=KAPPA)
    f = lambda x: R_hat(st, ZETA, -x, back="mp", dps=dps, h=h, method=method)  # noqa: E731
    a, b = mp.log(mp.mpf("0.0915")), mp.log(mp.mpf("0.0925"))
    fa, fb = f(a), f(b)
    assert fa * fb < 0, (fa, fb)
    n = 0
    while abs(b - a) > mp.mpf(10) ** -20:
        c = (a + b) / 2
        fc = f(c)
        n += 1
        if fa * fc <= 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
    x = (a + b) / 2
    return mp.exp(x), n, f(x), st


t_all = time.time()
configs = [(30, None, "A"), (30, None, "B"), (30, "half", "A"), (50, None, "A")]
if not QUICK:
    configs += [(50, None, "B"), (50, "half", "A")]


def default_h(dps):
    """Default mpmath DE step used in npbgeom.moments (same thresholds)."""
    return mp.mpf(1) / (32 if dps <= 22 else 64 if dps <= 45 else 128)


for dps, hh, meth in configs:
    t0 = time.time()
    h = None if hh is None else default_h(dps) / 2
    z, n, res_own, st = root(dps, h, meth)
    other = "B" if meth == "A" else "A"
    res_other = R_hat(st, ZETA, -mp.log(z), back="mp", dps=dps, h=h, method=other)
    rows.append({"working precision (digits)": dps, "DE step": "default" if h is None else f"h/2 = {mp.nstr(h, 6)}",
                 "curvature method for root": meth, "bisection steps": n,
                 "zt* (unrounded)": mp.nstr(z, 22), "R_hat at root (same method)": mp.nstr(res_own, 5),
                 f"R_hat at root (other method)": mp.nstr(res_other, 5),
                 "rounded to 4 decimals": mp.nstr(mp.mpf(round(float(z) * 10000)) / 10000, 4),
                 "run time [s]": f"{time.time() - t0:.1f}"})
    print(rows[-1], flush=True)
zs = [mp.mpf(r["zt* (unrounded)"]) for r in rows]
spread = max(zs) - min(zs)
print(f"spread of zt* over all configurations: {mp.nstr(spread, 3)}")
print(f"distance of zt* from the rounding boundary 0.09195: {mp.nstr(mp.mpf('0.09195') - zs[0], 6)}")
print(f"python {platform.python_version()}, mpmath {mp.__version__}; total {time.time() - t_all:.1f} s")
out = os.path.join(ROOT, "data", "table2_entry_check.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print("wrote", os.path.relpath(out, ROOT))
