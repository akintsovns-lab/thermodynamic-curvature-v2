"""Shared Matplotlib style for the four figures (matches the submitted figures).

Palette: four categorical hues in fixed order (validated with a CVD checker:
adjacent-pair Delta E >= 10.5 under protanopia; every series also carries a
legend entry and a line style where the figure needs one).
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.path.join(ROOT, "figures", "out")
os.makedirs(OUT, exist_ok=True)

C = ["#0072B2", "#EE7733", "#009988", "#CC3311"]

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "dejavuserif", "font.size": 11,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "in", "ytick.direction": "in", "lines.linewidth": 2.0,
    "legend.frameon": False, "savefig.dpi": 300, "figure.dpi": 100,
})


def panel_label(ax, s):
    ax.text(0.0, 1.0, s, transform=ax.transAxes, ha="left", va="bottom", fontsize=12)


def save(fig, name, columns, rows):
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".png"), bbox_inches="tight")
    with open(os.path.join(OUT, name + ".csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(columns)
        w.writerows(rows)
    print("wrote", name)
