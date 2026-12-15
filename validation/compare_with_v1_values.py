"""Cross-check of the revised package against the values stored by the code released
with the original submission (v1.0.x, github.com/NewArtY/thermodynamic-curvature,
Zenodo concept DOI 10.5281/zenodo.23746821, MIT licence).

The v1 values are read from its data/figures_numbers.json ("checks_against_report");
set V1_DATA to that file.  Each v1 quantity is matched to the entry of
data/numbers_recomputed.csv that has the same id (mapping below); quantities that the
revised package does not output are listed as 'not in revised output'.
Output: data/compare_with_v1_values.csv
"""
import csv, json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src = os.environ.get("V1_DATA")
if not src or not os.path.exists(src):
    sys.exit("set V1_DATA to the v1 data/figures_numbers.json")
v1 = json.load(open(src))["checks_against_report"]
rev = {r["id"]: r for r in csv.DictReader(open(os.path.join(ROOT, "data", "numbers_recomputed.csv")))}
MAP = {"r0(1)": "T1-r0-1", "r0(0)": "T1-r0-0", "Gamma_B(1)": "GammaB-1", "C(1.2)": "C-1.2",
       "lim zstar/k2 (1)": "zt*-lead"}
for kap in ("0.05", "0.1", "0.15", "0.2", "0.24"):
    for zeta in ("0.1", "1", "10"):
        MAP[f"zstar({kap},{zeta})"] = f"T2-{zeta}-{kap}"
rows, nmatch, worst = [], 0, 0.0
for k, v in v1.items():
    rid = MAP.get(k)
    if rid in rev:
        r = float(rev[rid]["recomputed_value"]); rel = abs(r - v["value"]) / abs(v["value"])
        nmatch += 1; worst = max(worst, rel)
        rows.append([k, repr(v["value"]), rid, rev[rid]["recomputed_value"], f"{rel:.2e}", "Y" if rel < 1e-9 else "N"])
    else:
        rows.append([k, repr(v["value"]), "", "", "", "not in revised output"])
out = os.path.join(ROOT, "data", "compare_with_v1_values.csv")
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["v1 quantity", "v1 value", "revised id", "revised value (10 s.f.)", "rel. difference", "agree (<1e-9)"])
    w.writerows(rows)
print(f"{nmatch} common quantities, worst relative difference {worst:.2e}; wrote {os.path.relpath(out, ROOT)}")
