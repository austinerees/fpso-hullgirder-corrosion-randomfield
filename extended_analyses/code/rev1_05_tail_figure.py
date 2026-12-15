"""Appendix B: Figure B.1 and Table B.1 data from tail_verification.json (R1-10)."""
import json, os, numpy as np
from scipy import stats
from figstyle import plt, save
from rev1_common import RES, CODE, rl
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
T = json.load(open(os.path.join(RES, "tail_verification.json")))
INF = float("inf"); f = lambda x: INF if str(x) in ("inf", "Infinity") else float(x)
C = json.load(open(os.path.join(RES, "rev1_compiled.json")))
NB = T[0]["nbig"]; kb = f"KDE_{NB//1000}k_silverman"
models = [("KDE_2k_silverman", "KDE, 2 000 samples, Silverman $h$ (production)", "o", "k", "-"),
          ("KDE_2k_x0.5", "KDE, 2 000 samples, 0.5$h$", "v", "#2e86c1", "none"),
          ("KDE_2k_x1.5", "KDE, 2 000 samples, 1.5$h$", "^", "#2e86c1", "none"),
          ("KDE_2k_scott", "KDE, 2 000 samples, Scott $h$", "s", "#85c1e9", "none"),
          (kb, "KDE, " + f"{NB:,}".replace(",", " ") + " new samples", "D", "#c0392b", "--"),
          ("weibull_min_2k", "Weibull (minimum) fit, 2 000 samples", "<", "#e67e22", "none"),
          ("gumbel_l_2k", "Gumbel (left-skewed) fit, 2 000 samples", ">", "#8e44ad", "none")]
X0, XI = 0.2, 300.0
xmap = lambda L: X0 if L == 0 else (XI if L == INF else L)
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.0), constrained_layout=True)
LCS_all = [INF if s == "inf" else float(s) for s in C["LCS"]]
for j, m in enumerate(("sag", "hog")):
    ax = axs[0, j]; recs = [r for r in T if r["mode"] == m]
    x = [xmap(f(r["Lc"])) for r in recs]
    # production bootstrap band
    lo = []; hi = []; xb = []
    for d in C["table5"]:
        L = f(d["Lc"]); xb.append(xmap(L)); lo.append(d[m]["ci"][0]); hi.append(d[m]["ci"][1])
    ax.fill_between(xb, lo, hi, color="0.85", lw=0, label="bootstrap 95 % CI (production, Table 5)")
    for k, lab, mk, col, ls in models:
        y = [r["results"][k]["beta_is"] for r in recs]
        ax.plot(x, y, marker=mk, ls=ls, color=col, ms=4 if mk != "o" else 3.5, lw=0.9, mfc=col if mk in "oD" else "none", label=lab)
    ax.set_xscale("log"); ax.set_xlim(0.14, 450)
    ax.xaxis.set_major_locator(FixedLocator([X0, 2, 10, 20, 50, XI])); ax.xaxis.set_major_formatter(FixedFormatter(["0", "2", "10", "20", "50", "∞"]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"Correlation length $L_\mathrm{c}$ (m)"); ax.set_ylabel(r"Annual $\beta$ (25 y, $f_\mathrm{env}$ = 0.5)")
    ax.set_title(f"({'AB'[j]}) {'Sagging' if m == 'sag' else 'Hogging'}", loc="left", fontweight="bold", fontsize=9)
h, l = axs[0, 0].get_legend_handles_labels()
# lower-tail CDFs for sagging at Lc = 0 and inf
for j, L in enumerate((0.0, INF)):
    ax = axs[1, j]
    key = f"base__age__25__sag__{L}"
    z1 = np.load(os.path.join(CODE, "results", "block_base.npz"))
    x2k = z1[key].astype(float) / 1e12
    xb = np.load(os.path.join(RES, f"tail_N{NB}_sag_{L}.npy")).astype(float) / 1e12
    for xs, lab, col, ls in ((np.sort(xb), "empirical, " + f"{NB:,}".replace(",", " ") + " new samples", "#c0392b", "-"),
                            (np.sort(x2k), "empirical, 2 000 samples", "k", "-")):
        p = (np.arange(1, len(xs) + 1) - 0.5) / len(xs)
        ax.step(xs, p, where="mid", color=col, lw=1.0 if col == "k" else 1.4, label=lab)
    kd = rl.KDEDist(x2k * 1e12); g = np.linspace(x2k.min() - 1.2, np.percentile(x2k, 50), 400)
    ax.plot(g, kd.cdf(g * 1e12), "--", color="#2e86c1", lw=1.1, label="KDE, 2 000 samples (production)")
    best, fits = rl.fit_mu(x2k * 1e12)
    for fam, col, lab in (("weibull_min", "#e67e22", "Weibull fit"), ("gumbel_l", "#8e44ad", "left-skewed Gumbel fit")):
        ax.plot(g, fits[fam]["dist"].cdf(g * 1e12), ":", color=col, lw=1.3, label=lab)
    rec = [r for r in T if r["mode"] == "sag" and f(r["Lc"]) == L][0]
    ps = rec["results"]["KDE_2k_silverman"]["p_star"]; ms_ = rec["results"]["KDE_2k_silverman"]["Mu_star"] / 1e12
    ax.plot([ms_], [ps], "*", color="k", ms=8, zorder=7, label="FORM design point (production)")
    ax.set_yscale("log"); ax.set_ylim(1e-5, 0.5); ax.set_xlim(g[0], g[-1])
    ax.set_xlabel(r"$M_\mathrm{u}$ sagging (GN m)"); ax.set_ylabel(r"$P(M_\mathrm{u} \leq m)$")
    ax.set_title(f"({'CD'[j]}) Lower tail, sagging, " + r"$L_\mathrm{c}$ = " + ("0" if L == 0 else "∞"), loc="left", fontweight="bold", fontsize=9)
    ax.axhline(1 / 2000, color="0.6", lw=0.6, ls="-.")
    ax.text(g[0] + 0.03 * (g[-1] - g[0]), 1 / 2000 * 1.25, "1/2 000", fontsize=6.5, ha="left", va="bottom", color="0.4")
    ax.legend(loc="lower right", fontsize=6.5, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
fig.legend(h, l, loc="outside upper center", ncol=3, fontsize=6.6, columnspacing=1.0, handlelength=2.2)
save(fig, OUT, "FigB1_tail_verification")
print("ok")
