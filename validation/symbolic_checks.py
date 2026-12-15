"""Run all symbolic (sympy) checks and write data/symbolic_checks.csv. Checks, not proofs."""
import csv
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from npbgeom import flatness_rigidity as F, virial as V  # noqa: E402

rows = []


def rec(name, result, ok, t0):
    rows.append({"check": name, "result": str(result)[:300], "pass": "PASS" if ok else "FAIL",
                 "run time [s]": f"{time.time() - t0:.1f}"})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {str(result)[:160]}", flush=True)


t0 = time.time(); r = F.check_convention_generic(); rec("Eq. (R) == Christoffel/Ricci scalar for generic phi", r, r == 0, t0)
t0 = time.time(); r = V.symbolic_check_R0(); rec("Eq. (R0-general) == Eq. (R0-virial) (A1, B2 arbitrary)", r, r == 0, t0)
t0 = time.time(); r = F.check_flat_examples(dps=60)
for k, v in r.items():
    nz = "non-zero" in k
    ok = all(abs(x) > 1e-3 for x in v) if nz else all(abs(x) < 1e-45 for x in v)
    rec(f"Corollary 1 / counterexamples, 3 test points, 60 digits: {k}", [f"{float(x):.3g}" for x in v], ok, t0)
for n in range(5):
    t0 = time.time(); dR, pred = F.first_order_deltaR(n)
    ok = abs(dR) < 1e-30 if n <= 2 else (abs(dR / pred - 1) < 1e-30 if n == 3 else abs(dR) > 1e-3)
    rec(f"Rigidity: delta R[y^{n}] (3-level DOS){' vs -3 b^2 H3/(2 z H2^2)' if n == 3 else ''}",
        f"{float(dR):.6g}" + (f" vs {float(pred):.6g}" if n == 3 else ""), ok, t0)
t0 = time.time(); r = F.tsallis_kaniadakis_first_order()
rec("First-order expansions F_q and F_kappa (residuals)", r, all(v == 0 for v in r.values()), t0)
t0 = time.time(); r = F.second_order_tsallis_cancellation()
rec("Classical Tsallis: O((q-1)^2) curvature cancels with consistent expansion; truncated expansion leaves it",
    {k: f"{float(v):.3g}" for k, v in r.items()}, abs(r["consistent O(eps^2)"]) < 1e-9 and abs(r["truncated O(eps)"]) > 1e-3, t0)
t0 = time.time(); r = V.vdw_dilute_R0()
rec("Dilute van der Waals gas (NR, B2 = b - a/T): R0 == b + a/(3T)", r, r == 0, t0)
with open(os.path.join(ROOT, "data", "symbolic_checks.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
