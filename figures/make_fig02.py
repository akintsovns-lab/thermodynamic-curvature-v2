"""Fig. 2: particle-antiparticle pair at zero net charge (R^FR)."""
import numpy as np
from _style import C, panel_label, plt, save

from npbgeom import antiparticles as A
from npbgeom.curvature import R_hat
from npbgeom.moments import phi_derivatives
from npbgeom.metric_curvature import ricci_scalar_hessian
from npbgeom.occupations import Statistics as S

FD, BE, MJ = S("bg", 1), S("bg", -1), S("bg", 0)
zz = np.logspace(-2, np.log10(30), 120)
rows = []
fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.0))
res = {}
for nm, st in (("FD", FD), ("BE", BE), ("MJ", MJ)):
    pair = np.array([float(A.R_hat_pair(st, z, 0.0)) for z in zz])
    rpt = np.array([float(A.RP_over_T_pair(st, z)) for z in zz])
    res[nm] = (pair, rpt)
    rows += [(nm, "pair", z, a, b) for z, a, b in zip(zz, pair, rpt)]
    if nm != "MJ":
        one, onep = [], []
        for z in zz:
            d = phi_derivatives(st, z, z)
            R = ricci_scalar_hessian(d)
            one.append(float(R)); onep.append(float(R * d[(0, 0)]))
        res[nm + "1"] = (np.array(one), np.array(onep))
        rows += [(nm, "one species", z, a, b) for z, a, b in zip(zz, one, onep)]
ax = axs[0]
for col, nm in ((C[0], "FD"), (C[1], "BE")):
    ax.loglog(zz, np.abs(res[nm][0]), color=col, label=nm)
    ax.loglog(zz, np.abs(res[nm + "1"][0]), "--", color=col)
ax.loglog(zz, np.abs(res["MJ"][0]), ":", color="k", label=r"MJ$^{\pm}$")
m = zz > 4
amp = abs(res["MJ"][0][-1]) / (zz[-1] ** -3.5 * np.exp(zz[-1]))
ax.loglog(zz[m], 1.4 * amp * zz[m] ** -3.5 * np.exp(zz[m]), "--", color="0.45", lw=1)
ax.text(5, 3e5, r"$\propto\!\zeta^{-7/2}e^{\zeta}$", color="0.4")
ax.plot([], [], color="0.3", label="with antiparticles"); ax.plot([], [], "--", color="0.3", label="one species")
ax.set_xlabel(r"$\zeta=m/T$"); ax.set_ylabel(r"$|\hat R^{\mathrm{FR}}|$ at $\mu=0$"); ax.legend(loc="upper left")
ax.set_xlim(zz[0], zz[-1]); panel_label(ax, "(a)")
ax = axs[1]
for col, nm in ((C[0], "FD"), (C[1], "BE")):
    ax.semilogx(zz, res[nm][1], color=col); ax.semilogx(zz, res[nm + "1"][1], "--", color=col)
ax.semilogx(zz, res["MJ"][1], ":", color="k")
ax.axhline(0, color="0.6", lw=0.8); ax.axhline(-0.25, color="0.6", ls=":", lw=1)
ax.text(1.2e-2, -0.243, r"$-1/4$", color="0.4")
ax.set_ylim(-0.3, 0.3); ax.set_xlim(zz[0], zz[-1])
ax.set_xlabel(r"$\zeta=m/T$"); ax.set_ylabel(r"$R^{\mathrm{FR}}P/T$ at $\mu=0$"); panel_label(ax, "(b)")
fig.tight_layout()
save(fig, "fig2_antiparticles", ["statistics", "case", "zeta", "R_hat", "R P/T"], rows)
