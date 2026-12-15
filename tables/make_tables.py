"""Write Tables 1 and 2 directly from the code: LaTeX bodies (tables/out/*.tex) and
machine-readable versions with printed and unrounded values (tables/out/*.csv)."""
import csv
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import mpmath as mp  # noqa: E402

from npbgeom import deformed as Df, virial as V  # noqa: E402

OUT = os.path.join(ROOT, "tables", "out")
os.makedirs(OUT, exist_ok=True)
mp.mp.dps = 30


def fmt(x, nd):
    return f"${float(x):.{nd}f}$"


zs = [0, 0.1, 0.5, 1, 2, 4, 8]
r0d = [4, 5, 5, 5, 5, 5, 5]
with open(os.path.join(OUT, "table1_r0_Xi.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["zeta", "r0_printed", "r0_unrounded", "Xi_printed", "Xi_unrounded"])
    for z, d in zip(zs, r0d):
        r0v, xiv = V.r0(z), (mp.mpf(1) if z == 0 else V.Xi(z))
        w.writerow([f"{z:g}", f"{float(r0v):.{d}f}", mp.nstr(r0v, 15), f"{float(xiv):.4f}" if z else "1", mp.nstr(xiv, 15)])
lines = [r"\begin{tabular}{lccccccc}", r"\toprule",
         r"$\zeta$ & " + " & ".join(f"${z:g}$" for z in zs) + r"\\", r"\midrule",
         r"$r_{0}$ & " + " & ".join(fmt(V.r0(z), d) for z, d in zip(zs, r0d)) + r"\\",
         r"$\Xi$ & $1$ & " + " & ".join(fmt(V.Xi(z), 4) for z in zs[1:]) + r"\\", r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "table1_r0_Xi.tex"), "w").write("\n".join(lines) + "\n")
ks = [0.01, 0.05, 0.10, 0.15, 0.20, 0.24]
lines = [r"\begin{tabular}{lcccccc}", r"\toprule",
         r"$\kappa$ & " + " & ".join(f"${k:.2f}$" for k in ks) + r"\\", r"\midrule"]
t2rows = []
for z in (0.1, 1, 10):
    vals = []
    for k in ks:
        vm = Df.zt_star(k, z); v = float(vm)
        t2rows.append([f"{z:g}", f"{k:.2f}", None, mp.nstr(vm, 15)])
        vals.append(f"${v:.5f}$" if v < 0.01 else f"${v:.4f}$")
        t2rows[-1][2] = vals[-1].strip("$")
    lines.append(rf"$\zt_{{*}}$ ($\zeta={z:g}$) & " + " & ".join(vals) + r"\\")
lines += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(OUT, "table2_zstar.tex"), "w").write("\n".join(lines) + "\n")
with open(os.path.join(OUT, "table2_zstar.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["zeta", "kappa", "zt_star_printed", "zt_star_unrounded"]); w.writerows(t2rows)
print("wrote tables/out/table1_r0_Xi.{tex,csv} and table2_zstar.{tex,csv}")
