"""Figures 3 and 4 regenerated in Python with the harmonised notation (d_m instead of d-bar).
Fig. 3: spatial factor S_i = d_i/d_{m,i} (delta_G = 0, delta_S = 0.4, same seed for all Lc).
Fig. 4: moment-curvature curves (intact, CSR net, uniform d_m = t_c at 25 y, weakest of 2 000 realisations at Lc = 2 m)."""
import os, numpy as np
from figstyle import plt, save
from rev1_common import RA, rf, smith, fpso
OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
sec, y, z, tc, tp = RA.sec, RA.y / 1e3, RA.z / 1e3, RA.tc, RA.tp
# ---------------- Figure 3
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.35), constrained_layout=True, sharey=True)
for ax, Lc, lab in zip(axs, (0.5, 2.0, 10.0), "ABC"):
    Z, k, en = rf.gaussian_field(RA.y, RA.z, Lc, 1, 2026, "exp", 0.95)
    S = rf.lognormal_unit(Z, 0.4)[0]
    sc = ax.scatter(y, z, c=S, s=5, cmap="magma_r", vmin=0.3, vmax=2.0, lw=0)
    ax.set_aspect("equal"); ax.set_xlim(-26, 26); ax.set_ylim(-1.5, 25)
    ax.set_title(f"({lab}) " + r"$L_\mathrm{c}$" + f" = {Lc:g} m", loc="left", fontweight="bold", fontsize=9)
    ax.set_xlabel(r"$y$ (m)")
axs[0].set_ylabel(r"$z$ (m)")
cb = fig.colorbar(sc, ax=axs, shrink=0.85, pad=0.02)
cb.set_label(r"Spatial factor $S_i = d_i\,/\,d_{\mathrm{m},i}$")
save(fig, OUT, "Fig03_realisations")
# ---------------- Figure 4
cases = []
cases.append(("Intact (gross)", None, "k", "-"))
cases.append((r"CSR net (0.5$t_\mathrm{c}$)", 0.5 * tc, "#2b7bba", "--"))
cases.append((r"Uniform, 25 years ($d_\mathrm{m}$ = $t_\mathrm{c}$)", tc.copy(), "#e67e22", "-."))
import json
X = json.load(open(os.path.join(RA_CODE := os.path.dirname(RA.__file__), "results", "extra.json")))
# weakest realisation of the 2 000 (25 y, Lc = 2 m) as stored by analyses_extra.py (also used in Figure 10)
WEAK = {m: np.array(X["seq"][m]["d_worst"]) for m in ("sag", "hog")}
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), constrained_layout=True)
for ax, mode, lab in zip(axs, ("hog", "sag"), ("(A) Hogging", "(B) Sagging")):
    sgn = 1 if mode == "hog" else -1
    for name, dd, col, ls in cases + [(r"Random field, weakest of 2 000 ($L_\mathrm{c}$ = 2 m)", WEAK[mode], "#c0392b", ":")]:
        ck, cm, Mu, Ku = smith.curve(sec, dd, mode=mode, nstep=160, dk=0.02)
        if dd is WEAK[mode]: print(mode, "weakest Mu (GN m):", Mu / 1e12)
        ax.plot(sgn * ck * 1e6, sgn * cm / 1e12, color=col, ls=ls, lw=1.3, label=name)
    ax.set_xlabel(r"Curvature ($10^{-3}$ 1/m)"); ax.set_ylabel("Bending moment (GN m)")
    ax.set_title(lab, loc="left", fontweight="bold", fontsize=9)
axs[0].legend(loc="lower right", fontsize=7)
save(fig, OUT, "Fig04_moment_curvature")
print("ok")
