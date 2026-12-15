"""Fig. 1: relativistic Fermi and Bose gases (Fisher-Rao/Ruppeiner curvature R^FR)."""
import numpy as np
from _style import C, panel_label, plt, save

from npbgeom import bec, virial as V
from npbgeom.curvature import R_hat
from npbgeom.occupations import Statistics as S

FD, BE = S("bg", 1), S("bg", -1)
rows = []
fig, axs = plt.subplots(1, 3, figsize=(12.4, 3.9))
# (a)
ax = axs[0]
zt = np.logspace(-6, np.log10(1 - 1e-6), 160)
for col, z in zip(C, (0, 1, 10)):
    r0 = float(V.r0(z))
    for st, ls in ((FD, "-"), (BE, "--")):
        y = np.array([float(R_hat(st, z, -np.log(x))) for x in zt]) / r0
        ax.plot(zt, y, ls, color=col)
        rows += [("a", st.label(), z, x, v) for x, v in zip(zt, y)]
ax.axhline(0, color="0.6", lw=0.8)
ax.set_xscale("log"); ax.set_xlim(1e-6, 1); ax.set_ylim(-1.25, 3)
ax.set_xlabel(r"$\tilde z$"); ax.set_ylabel(r"$\hat R^{\mathrm{FR}}/r_0(\zeta)$")
h = [plt.Line2D([], [], color=c) for c in C[:3]] + [plt.Line2D([], [], color="k"), plt.Line2D([], [], color="k", ls="--")]
ax.legend(h, [r"$\zeta=0$", r"$\zeta=1$", r"$\zeta=10$", "FD", "BE"], ncol=2, loc="upper left")
panel_label(ax, "(a)")
# (b)
ax = axs[1]
zz = np.logspace(-2, 3, 200)
r0 = np.array([float(V.r0(z)) for z in zz])
ax.loglog(zz, r0, color=C[0], label=r"$r_0(\zeta)$")
m = zz < 0.9
ax.loglog(zz[m], (1 - zz[m] ** 2) / 16, ":", color="k", label=r"$(1-\zeta^2)/16$")
ax.loglog(zz, 5 / (16 * np.sqrt(np.pi)) * zz ** -1.5, "--", color=C[1], lw=1.5,
          label=r"$\frac{5}{16\sqrt{\pi}}\zeta^{-3/2}$")
ax.set_ylim(1e-5, 2e-1); ax.set_xlabel(r"$\zeta=m/T$"); ax.set_ylabel(r"$r_0$")
ax.legend(loc="lower left"); panel_label(ax, "(b)")
rows += [("b", "r0", z, "", v) for z, v in zip(zz, r0)]
# (c)
ax = axs[2]
al = np.logspace(-11, 2, 160)
for col, z in zip(C, (0.1, 1, 10, 30)):
    G = float(bec.Gamma_B(z))
    y = np.array([float(R_hat(BE, z, a)) * np.sqrt(a) / G for a in al])
    ax.plot(al, y, color=col, label=rf"$\zeta={z:g}$")
    rows += [("c", "BE", z, a, v) for a, v in zip(al, y)]
ax.axhline(1, color="k", ls=":", lw=1.5)
ax.set_xscale("log"); ax.set_ylim(0, 2.5); ax.set_xlim(al[0], al[-1])
ax.set_xlabel(r"$\alpha=(m-\mu)/T$"); ax.set_ylabel(r"$\sqrt{\alpha}\,\hat R^{\mathrm{FR}}_{\mathrm{BE}}/\Gamma_{\mathrm{B}}(\zeta)$")
ax.legend(loc="upper left"); panel_label(ax, "(c)")
fig.tight_layout()
save(fig, "fig1_bg", ["panel", "series", "zeta", "x", "y"], rows)
