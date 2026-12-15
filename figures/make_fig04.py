"""Fig. 4: Kaniadakis Bose gas, sign inversion (R^chi)."""
import numpy as np
import mpmath as mp
from _style import C, panel_label, plt, save

from npbgeom import deformed as Df
from npbgeom.curvature import R_hat
from npbgeom.occupations import Statistics as S

rows = []
fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.0))
ax = axs[0]
zt = np.logspace(-4, np.log10(1 - 1e-7), 200)
y0 = [float(R_hat(S("bg", -1), 1, -np.log(x))) for x in zt]
ax.plot(zt, y0, "--", color="k", label=r"$\kappa=0$")
rows += [("a", "kappa=0", x, v) for x, v in zip(zt, y0)]
for col, k in zip(C, (0.05, 0.10, 0.15, 0.20)):
    st = S("kaniadakis", -1, kappa=k)
    y = [float(R_hat(st, 1, -np.log(x), method="A")) for x in zt]
    ax.plot(zt, y, color=col, label=rf"$\kappa={k:.2f}$")
    zs = float(Df.zt_star(k, 1))
    ax.plot([zs], [0], "o", mfc="white", mec=col, ms=8, mew=1.8)
    rows += [("a", f"kappa={k}", x, v) for x, v in zip(zt, y)]
ax.axhline(0, color="0.6", lw=0.8)
ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=0.1, linscale=0.5)
ax.set_ylim(-15, 15); ax.set_xlim(1e-4, 1)
ax.set_yticks([-10, -1, -0.1, 0, 0.1, 1, 10]); ax.set_yticklabels(["$-10$", "$-1$", "$-0.1$", "0", "0.1", "1", "10"])
ax.set_xlabel(r"$\tilde z$"); ax.set_ylabel(r"$\hat R^{\chi}_{\mathrm{BE}}$")
ax.legend(ncol=2, loc="upper left"); panel_label(ax, "(a)")
ax = axs[1]
ks = np.logspace(np.log10(0.0045), np.log10(0.24), 28)
for col, z in zip(C, (0.1, 1, 10)):
    y = [float(Df.zt_star(k, z)) / k ** 2 for k in ks]
    ax.plot(ks, y, color=col, label=rf"$\zeta={z:g}$")
    lead = float(Df.crossover_ratio(z) * 4 * mp.besselk(2, z) / (mp.exp(z) * mp.besselk(2, 2 * z)))
    ax.plot([0.0042], [lead], "<", mfc="white", mec=col, ms=9, mew=1.8, clip_on=False)
    rows += [("b", f"zeta={z}", k, v) for k, v in zip(ks, y)] + [("b", f"zeta={z} leading", 0, lead)]
ax.plot([], [], "<", mfc="white", mec="0.3", ms=9, mew=1.8, label="leading order")
ax.set_xscale("log"); ax.set_xlim(0.0042, 0.24); ax.set_ylim(1.5, 16.5)
ax.set_xlabel(r"$\kappa$"); ax.set_ylabel(r"$\tilde z_{*}/\kappa^2$")
ax.legend(ncol=2, loc="lower left"); panel_label(ax, "(b)")
fig.tight_layout()
save(fig, "fig4_kaniadakis", ["panel", "series", "x", "y"], rows)
