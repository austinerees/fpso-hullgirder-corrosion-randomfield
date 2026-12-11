"""Revised Figures 5, 6, 8 and 9 regenerated from the compiled solver outputs (rev1_compiled.json),
extended sweep Lc = 0, 0.5, 1, 2, 5, 10, 15, 20, 50, 100 m and infinity."""
import json, os, numpy as np
from figstyle import plt, save
from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter, NullLocator
from rev1_common import RES
OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
J = json.load(open(os.path.join(RES, "rev1_compiled.json")))
INF = float("inf")
LCS = [INF if s == "inf" else float(s) for s in J["LCS"]]
X0, XINF = 0.2, 300.0
X = np.array([X0 if L == 0 else (XINF if L == INF else L) for L in LCS])
COL = {10: "#1f4e79", 15: "#2e86c1", 20: "#85c1e9", 25: "#e67e22", 30: "#c0392b"}
MODE = {"sag": "Sagging", "hog": "Hogging"}


def setLc(ax, label=True):
    ax.set_xscale("log"); ax.set_xlim(0.14, 450)
    ticks = [X0, 0.5, 1, 2, 5, 10, 15, 20, 50, 100, XINF]
    labs = ["0", "0.5", "1", "2", "5", "10", "", "20", "50", "100", "∞"]
    ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.xaxis.set_major_formatter(FixedFormatter(labs))
    ax.xaxis.set_minor_locator(NullLocator())
    for xb in (0.3, 180):                                   # axis-break marks around the two limits
        ax.plot([xb / 1.08, xb * 1.08], [0, 0], transform=ax.get_xaxis_transform(), color="w", lw=3, clip_on=False, zorder=5)
        for s in (1 / 1.08, 1.08):
            ax.plot([xb * s / 1.03, xb * s * 1.03], [-0.012, 0.012], transform=ax.get_xaxis_transform(), color="k", lw=0.7, clip_on=False, zorder=6)
    if label: ax.set_xlabel(r"Correlation length $L_\mathrm{c}$ (m)")


def title(ax, s): ax.set_title(s, loc="left", fontweight="bold", fontsize=9)


# ---------------- Figure 5: mean and 5-95 % band
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), constrained_layout=True)
for ax, m in zip(axs, ("sag", "hog")):
    B = J["bands"][m]
    r = B["25"]; ax.fill_between(X, r["q05"], r["q95"], color=COL[25], alpha=0.22, lw=0, label="5–95 % band, 25 years")
    for T in (15, 20, 25, 30):
        r = B[str(T)]
        ax.plot(X, r["mean"], "o-", color=COL[T], ms=3, lw=1.0, label=f"{T} years")
        ax.axhline(r["unif"], color=COL[T], ls=":", lw=0.8)
    ax.axhline(J["csr"][m] / J["intact"][m], color="k", ls="--", lw=0.9, label=r"CSR net (0.5$t_\mathrm{c}$)")
    setLc(ax); ax.set_ylim(0.55, 0.95); ax.set_ylabel(r"$M_\mathrm{u}\,/\,M_\mathrm{u,intact}$")
    title(ax, f"({'A' if m == 'sag' else 'B'}) {MODE[m]}")
    if m == "sag":
        h, l = ax.get_legend_handles_labels(); order = [1, 2, 3, 4, 0, 5]
        ax.legend([h[i] for i in order], [l[i] for i in order], loc="lower left", ncol=2, fontsize=7, columnspacing=1.0, handlelength=1.8)
save(fig, OUT, "Fig05_Mu_bands_vs_Lc")

# ---------------- Figure 6: COV with critical correlation length
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.75), constrained_layout=True)
xd = np.array([X0, 1, 2, 5, XINF])
for ax, m in zip(axs, ("sag", "hog")):
    for blk, ls, lab in (("base", "-", r"two-level ($\delta_\mathrm{G}$ = 0.3, $\delta_\mathrm{S}$ = 0.4)"),
                         ("pureSpatial", "--", r"spatial only ($\delta_\mathrm{G}$ = 0, $\delta_\mathrm{S}$ = 0.5)")):
        for T in (15, 25):
            ax.plot(X, J["cov"][blk][m][str(T)], ls, marker="o", ms=3, color=COL[T], lw=1.0, label=f"{T} y, {lab}")
    if J["cov_dS"]:
        ax.plot(xd, J["cov_dS"]["dS0.2"][m], "v", color="0.5", ms=4, label=r"25 y, two-level, $\delta_\mathrm{S}$ = 0.2")
        ax.plot(xd, J["cov_dS"]["dS0.6"][m], "^", color="0.5", ms=4, label=r"25 y, two-level, $\delta_\mathrm{S}$ = 0.6")
    c = J["Lc_star"][m]; ax.axvline(c["Lc_star_m"], color="k", ls=":", lw=0.9)
    ax.plot([c["Lc_star_m"]], [100 * c["target"]], "D", mfc="w", mec="k", ms=4.5, zorder=6)
    ax.annotate(f"$L_\\mathrm{{c}}^*$ = {c['Lc_star_m']:.1f} m\n$L_\\mathrm{{c}}^*/(B/2)$ = {c['Lc_star_over_halfB']:.2f}",
                (c["Lc_star_m"], 100 * c["target"]), (0.24, 0.80) if m == "sag" else (0.24, 0.80), textcoords="axes fraction",
                fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.5, color="0.3"))
    setLc(ax); ax.set_ylim(0, 16.5); ax.set_ylabel(r"COV of $M_\mathrm{u}$ (%)")
    sec = ax.secondary_xaxis("top", functions=(lambda x: x / 24.0, lambda r: r * 24.0))
    sec.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.25, 0.5, 1, 2, 4])); sec.xaxis.set_major_formatter(FixedFormatter(["0.05", "0.1", "0.25", "0.5", "1", "2", "4"]))
    sec.xaxis.set_minor_locator(NullLocator()); sec.tick_params(labelsize=7.5, direction="in")
    sec.set_xlabel(r"$L_\mathrm{c}/(B/2)$", fontsize=8, labelpad=2)
    title(ax, f"({'A' if m == 'sag' else 'B'}) {MODE[m]}")
    ax.tick_params(top=False)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=7, handlelength=2.2, columnspacing=1.2)
save(fig, OUT, "Fig06_COV_vs_Lc")

# ---------------- Figure 8: reliability index
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.9), constrained_layout=True)
ref = {(r["case"], r["mode"], r["f_env"]): r["beta"] for r in J["ref"]}
ages = [10, 15, 20, 25, 30]
for j, m in enumerate(("sag", "hog")):
    ax = axs[0, j]; Bt = J["beta"][m]
    for T in ages:
        ax.plot(X, Bt[str(T)]["is_"], "o-", color=COL[T], ms=3, lw=1.0, label=f"{T} y")
        ax.plot(X, Bt[str(T)]["form"], "x", color=COL[T], ms=4, mew=0.8)
    ax.axhline(3.09, color="k", ls="--", lw=0.8); ax.axhline(ref[("csr_net", m, 0.5)], color="0.5", ls=":", lw=1.0)
    setLc(ax); ax.set_ylabel(r"Annual $\beta$ (GoG, $f_\mathrm{env}$ = 0.5)")
    ax.set_ylim(1.5, 6.6 if m == "sag" else 7.0); title(ax, f"({'AB'[j]}) {MODE[m]}")
    if j == 0: ax.legend(loc="lower left", ncol=3, fontsize=7, columnspacing=1.0)
    ax = axs[1, j]
    cc = {0.0: "#1f4e79", 2.0: "#2e86c1", 10.0: "#e67e22", 20.0: "#8e44ad", INF: "#c0392b"}
    for L, c in cc.items():
        k = LCS.index(L)
        ax.plot(ages, [Bt[str(T)]["is_"][k] for T in ages], "o-", color=c, ms=3, lw=1.0,
                label=r"$L_\mathrm{c}$ = " + ("∞" if L == INF else f"{L:g}") + " m")
        ax.plot(ages, [Bt[str(T)]["unr"][k] for T in ages], "--", color=c, lw=0.8)
    ax.axhline(3.09, color="k", ls="--", lw=0.8)
    ax.set_xlim(10, 30); ax.set_xticks(ages); ax.set_ylim(1, 7.0); ax.set_xlabel("Service age (years)"); ax.set_ylabel(r"Annual $\beta$")
    title(ax, f"({'CD'[j]}) {MODE[m]}; solid GoG, dashed unrestricted")
    if j == 0: ax.legend(loc="upper right", ncol=2, fontsize=7, columnspacing=1.0)
save(fig, OUT, "Fig08_beta")

# ---------------- Figure 9: non-conservatism map
from matplotlib.colors import LinearSegmentedColormap
cmap = plt.get_cmap("RdBu")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.9), constrained_layout=True)
ylab = []
for r in J["map_rows"]:
    w = r["d_over_tc"]; ylab.append(f"{w:.2f}" + (f" ({r['level']} y)" if r["basis"] == "age" else ""))
xl = ["0", "0.5", "1", "2", "5", "10", "15", "20", "50", "100", "∞"]
for j, m in enumerate(("sag", "hog")):
    ax = axs[j]; R = np.array(J["map"][m]); ni, nj = R.shape
    ax.imshow(R, origin="lower", cmap=cmap, vmin=0.6, vmax=1.4, aspect="auto", extent=(0.5, nj + 0.5, 0.5, ni + 0.5))
    # staircase boundary along cell edges between ratio >= 1 (below) and < 1 (above); never crosses a label
    yb = [next((i for i in range(ni) if R[i, k] < 1.0), ni) + 0.5 for k in range(nj)]
    xs, ys = [], []
    for k in range(nj):
        xs += [k + 0.5, k + 1.5]; ys += [yb[k], yb[k]]
    ax.plot(xs, ys, color="k", lw=1.6, solid_joinstyle="miter")
    for i in range(ni):
        for k in range(nj):
            dark = R[i, k] < 0.88
            ax.text(k + 1, i + 1, (f"{R[i,k]:.3f}" if abs(R[i, k] - 1) < 0.005 else f"{R[i,k]:.2f}"), ha="center", va="center", fontsize=6.0 if abs(R[i, k] - 1) >= 0.005 else 5.4, color="w" if dark else "k",
                    fontweight="bold" if dark else "normal")
    ax.set_xticks(range(1, nj + 1)); ax.set_xticklabels(xl, fontsize=7.5); ax.set_yticks(range(1, ni + 1))
    ax.set_yticklabels(ylab if j == 0 else [""] * ni, fontsize=7)
    ax.tick_params(top=False, right=False)
    ax.set_xlabel(r"$L_\mathrm{c}$ (m)")
    if j == 0: ax.set_ylabel(r"Mean wastage $d_\mathrm{m}/t_\mathrm{c}$ (service age)")
    title(ax, f"({'AB'[j]}) " + r"$M_\mathrm{u,5\%}/M_\mathrm{u,CSR}$, " + MODE[m].lower())
save(fig, OUT, "Fig09_nonconservative_map")
print("ok")
