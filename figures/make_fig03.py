"""Fig. 3: deep-dilute curvature at fixed deformation, zeta = 1 (R^chi)."""
import numpy as np
import mpmath as mp
from _style import C, panel_label, plt, save

from npbgeom import deformed as Df, virial as V
from npbgeom.curvature import R_hat
from npbgeom.occupations import Statistics as S

z = 1.0
rows = []
fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.0))
ax = axs[0]
al = np.logspace(-1, 5, 150)
ax.loglog(al, np.full_like(al, float(V.r0(z))), color="k", label="BG")
for col, q in zip(C, (1.01, 1.05, 1.1, 1.2)):
    st = S("tsallis", 1, q=q)
    y = np.array([abs(float(R_hat(st, z, a))) for a in al])
    ax.loglog(al, y, color=col, label=rf"$q={q:g}$")
    m = al >= 1
    gb = al[m] - z + 1 / (q - 1)
    ax.loglog(al[m], float(Df.C_q(q)) * gb ** -4, "--", color="k", lw=0.9)
    rows += [("a", f"Tsallis-FD q={q}", a, v) for a, v in zip(al, y)]
ax.plot([], [], "--", color="k", lw=0.9, label=r"$\mathcal{C}(q)\,\bar\gamma^{-4}$")
ax.set_ylim(1e-21, 1); ax.set_xlim(al[0], al[-1])
ax.set_xlabel(r"$\alpha=(m-\mu)/T$"); ax.set_ylabel(r"$|\hat R^{\chi}_{\mathrm{FD}}|$")
ax.legend(loc="lower left"); panel_label(ax, "(a)")
ax = axs[1]
al = np.logspace(0, 5, 120)
for col, k, lab in zip(C, (0.14, 1 / 6, 0.20, 0.24), (r"$\kappa=0.14$", r"$\kappa=1/6$", r"$\kappa=0.20$", r"$\kappa=0.24$")):
    st = S("kaniadakis", 0, kappa=k)
    y = np.array([abs(float(R_hat(st, z, a, back="mp", dps=30, method="A"))) for a in al])
    ax.loglog(al, y, color=col, label=lab)
    m = al >= 4
    g = al[m] - z
    ax.loglog(al[m], float(Df.K_kappa(k)) * g ** (1 / k - 6), "--", color="k", lw=0.9)
    rows += [("b", f"Kaniadakis-cl kappa={k:.6g}", a, v) for a, v in zip(al, y)]
ax.plot([], [], "--", color="k", lw=0.9, label=r"$\mathcal{K}(\kappa)\,\gamma^{1/\kappa-6}$")
ax.set_ylim(1e-13, 1e5); ax.set_xlim(1, 1e5)
ax.set_xlabel(r"$\alpha=(m-\mu)/T$"); ax.set_ylabel(r"$|\hat R^{\chi}|$ (classical)")
ax.legend(loc="lower left"); panel_label(ax, "(b)")
fig.tight_layout()
save(fig, "fig3_limits", ["panel", "series", "alpha", "abs R_hat"], rows)
