"""Generate all figures (300 ppi TIFF + vector PDF) into ../figures/.  Run after run_all.py,
analyses_extra.py and stage2_checks.py.  Uses Times New Roman when installed
(falls back to the metric-compatible Liberation Serif)."""
import json, sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
sys.path.insert(0, ".")
from hgrf import fpso, rf, smith

FONT = "Times New Roman" if any("Times New Roman" in f.name for f in font_manager.fontManager.ttflist) else "Liberation Serif"
plt.rcParams.update({"font.family": "serif", "font.serif": [FONT], "font.size": 9, "axes.linewidth": 0.6,
                     "mathtext.fontset": "stix", "pdf.fonttype": 42, "legend.frameon": False,
                     "xtick.direction": "in", "ytick.direction": "in"})
OUT = os.environ.get("FIG_OUT", "../figures"); os.makedirs(OUT, exist_ok=True)
W1, W2 = 3.35, 7.0          # single / double column width (in)
S = json.load(open("results/summary.json"))
X = json.load(open("results/extra.json"))
C2 = json.load(open("results/stage2_checks.json"))
MC = np.load("results/mc_samples.npz")
sec = fpso.build()
INT = S["intact"]; CSR = S["csr_net"]
LCS = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, np.inf]
LCX = [0.2, 0.5, 1, 2, 5, 10, 40]           # plotting positions (0 and inf mapped)
LCLAB = ["0", "0.5", "1", "2", "5", "10", "∞"]
COL = ["#1b4f72", "#2e86c1", "#85c1e9", "#e67e22", "#c0392b"]


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.tiff", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(f"{OUT}/{name}.pdf")
    fig.savefig(f"{OUT}/{name}.png", dpi=300)
    plt.close(fig)


def rows(block="base", basis="age", mode="sag", level=None):
    r = [x for x in S["rows"] if x["block"] == block and x["basis"] == basis and x["mode"] == mode
         and (level is None or float(x["level"]) == float(level))]
    return r


def lcpos(Lc):
    Lc = float(Lc)
    return LCX[[0.0, 0.5, 1.0, 2.0, 5.0, 10.0, np.inf].index(Lc)] if Lc in LCS else Lc


def samples(block, basis, level, mode, Lc):
    k = f"{block}__{basis}__{level}__{mode}__{Lc}"
    return MC[k].astype(float)


def setx(ax):
    ax.set_xscale("log"); ax.set_xticks(LCX); ax.set_xticklabels(LCLAB); ax.minorticks_off()
    ax.set_xlabel("Correlation length $L_c$ (m)")


# ---------------- Fig 1: section ----------------------------------------------------
def fig01():
    fig, ax = plt.subplots(figsize=(W2, 2.9))
    grp = {"deck": "Deck", "bottom": "Bottom shell", "innerbottom": "Inner bottom", "side": "Side shell",
           "innerside": "Inner side", "clbhd": "CL bulkhead", "girder": "Girders", "stringer": "Stringers",
           "bilge": "Bilge", "corner": "Hard corners"}
    mk = dict(corner="s", bilge="o", girder="|", stringer="_")
    cols = plt.cm.tab10(np.linspace(0, 1, 10))
    for (g, lab), c in zip(grp.items(), cols):
        i = sec["tag"] == g
        ax.scatter(sec["y"][i] / 1e3, sec["z"][i] / 1e3, s=7 if g != "corner" else 12, marker=mk.get(g, "^"),
                   color=c, label=lab, lw=0.6)
    ax.set_aspect("equal"); ax.set_xlabel("y (m)"); ax.set_ylabel("z above baseline (m)")
    ax.legend(ncol=5, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    ax.set_title(f"393 Smith elements; L = 264 m, B = 48 m, D = 23.2 m (representative, author-defined)", fontsize=8)
    fig.tight_layout(); save(fig, "Fig01_section")


# ---------------- Fig 2: realisations -------------------------------------------------
def fig02():
    m = sec["tc"] * 1.0
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.2), sharey=True)
    for ax, Lc, lab in zip(axs, (0.5, 2.0, 10.0), "ABC"):
        d, _ = rf.hierarchical_wastage(m, sec["y"], sec["z"], Lc, 1, 99, 0.0, 0.4, sec["tp"])
        sc = ax.scatter(sec["y"] / 1e3, sec["z"] / 1e3, c=d[0] / m, s=5, cmap="magma_r", vmin=0.3, vmax=2.0)
        ax.set_aspect("equal"); ax.set_title(f"({lab}) $L_c$ = {Lc:g} m", loc="left", fontweight="bold", fontsize=9)
        ax.set_xlabel("y (m)")
    axs[0].set_ylabel("z (m)")
    cb = fig.colorbar(sc, ax=axs, shrink=0.85, pad=0.01); cb.set_label("Spatial factor $S_i = d_i/\\bar d_i$")
    save(fig, "Fig02_realisations")


# ---------------- Fig 3: moment-curvature --------------------------------------------
def fig03():
    m25 = sec["tc"]
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.6))
    for ax, mode, lab in zip(axs, ("hog", "sag"), "AB"):
        sg = 1 if mode == "hog" else -1
        for d, ls, l in ((None, "-", "Intact (gross)"), (0.5 * sec["tc"], "--", "CSR net (0.5$t_c$)"),
                         (m25, "-.", "Uniform, 25 years ($\\bar d = t_c$)")):
            k, mm, Mu, Ku = smith.curve(sec, d, mode=mode, nstep=160, dk=0.02)
            ax.plot(sg * k * 1e3 * 1e3, sg * mm / 1e12, ls, lw=1, label=l, color="k" if d is None else None)
        dd = np.array(X["seq"][mode]["d_worst"]); k, mm, Mu, Ku = smith.curve(sec, dd, mode=mode, nstep=160, dk=0.02)
        ax.plot(sg * k * 1e6, sg * mm / 1e12, ":", lw=1.2, color="C3", label="Random field, weakest of 2000 ($L_c$ = 2 m)")
        ax.set_xlabel("Curvature (10$^{-3}$ 1/m)"); ax.set_ylabel("Bending moment (GN m)")
        ax.set_title(f"({lab}) {'Hogging' if mode=='hog' else 'Sagging'}", loc="left", fontweight="bold")
    axs[0].legend(fontsize=6.5, loc="lower right")
    fig.tight_layout(); save(fig, "Fig03_moment_curvature")


# ---------------- Fig 4 & 5: mean bands and COV vs Lc --------------------------------
def fig04_05():
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.7), sharey=False)
    for ax, mode, lab in zip(axs, ("sag", "hog"), "AB"):
        for T, c in zip((15, 20, 25, 30), COL[1:]):
            r = sorted(rows("base", "age", mode, T), key=lambda x: float(x["Lc"]))
            x = [lcpos(q["Lc"]) for q in r]
            q05 = [np.percentile(samples("base", "age", T, mode, q["Lc"]), 5) / INT[mode] for q in r]
            q95 = [np.percentile(samples("base", "age", T, mode, q["Lc"]), 95) / INT[mode] for q in r]
            mu = [q["mean"] / INT[mode] for q in r]
            if T == 25:
                ax.fill_between(x, q05, q95, color=c, alpha=0.25, lw=0, label="5–95 % band, 25 years")
            ax.plot(x, mu, "o-", color=c, ms=3, lw=1, label=f"{T} years")
            ax.axhline(r[0]["Mu_uniform_mean"] / INT[mode], color=c, ls=":", lw=0.8)
        ax.axhline(CSR[mode] / INT[mode], color="k", ls="--", lw=1, label="CSR net (0.5$t_c$)")
        setx(ax); ax.set_ylabel("$M_u$ / $M_{u,intact}$")
        ax.set_title(f"({lab}) {'Sagging' if mode=='sag' else 'Hogging'}", loc="left", fontweight="bold")
    axs[0].legend(fontsize=6.5, ncol=1, loc="lower left")
    fig.tight_layout(); save(fig, "Fig04_Mu_bands_vs_Lc")
    # COV
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.5))
    for ax, mode, lab in zip(axs, ("sag", "hog"), "AB"):
        for blk, ls, nm in (("base", "-", "two-level ($\\delta_G$=0.3, $\\delta_S$=0.4)"),
                            ("pureSpatial", "--", "spatial only ($\\delta_G$=0, $\\delta_S$=0.5)")):
            for T, c in zip((15, 25), (COL[1], COL[3])):
                r = sorted(rows(blk, "age", mode, T), key=lambda x: float(x["Lc"]))
                ax.plot([lcpos(q["Lc"]) for q in r], [100 * q["cov"] for q in r], ls, marker="o", ms=3, lw=1,
                        color=c, label=f"{T} y, {nm}")
        for blk, mk in (("dS0.2", "v"), ("dS0.6", "^")):
            r = sorted(rows(blk, "age", mode, 25), key=lambda x: float(x["Lc"]))
            ax.plot([lcpos(q["Lc"]) for q in r], [100 * q["cov"] for q in r], mk, color="grey", ms=3.5,
                    label=f"25 y, two-level, $\\delta_S$={blk[2:]}")
        setx(ax); ax.set_ylabel("COV of $M_u$ (%)")
        ax.set_title(f"({lab}) {'Sagging' if mode=='sag' else 'Hogging'}", loc="left", fontweight="bold")
    axs[1].legend(fontsize=6, loc="upper left")
    fig.tight_layout(); save(fig, "Fig05_COV_vs_Lc")


# ---------------- Fig 6: histograms + fits ------------------------------------------
def fig06():
    from hgrf import reliability as rl
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.3), sharey=False)
    for ax, Lc, lab in zip(axs, (0.0, 2.0, np.inf), "ABC"):
        x = samples("base", "age", 25, "sag", Lc) / 1e12
        best, fits = rl.fit_mu(x)
        ax.hist(x, bins=40, density=True, color="#aab7b8", edgecolor="white", lw=0.3)
        g = np.linspace(x.min(), x.max(), 300)
        for nm, ls in (("normal", "-"), ("lognormal", "--"), ("weibull_min", "-."), ("gumbel_l", ":")):
            if nm in fits:
                ax.plot(g, fits[nm]["dist"].pdf(g), ls, lw=1, label=f"{nm}{' *' if nm == best else ''}")
        ax.axvline(CSR["sag"] / 1e12, color="k", lw=0.8, ls="-.")
        ax.set_title(f"({lab}) $L_c$ = {LCLAB[LCS.index(Lc)]} m", loc="left", fontweight="bold")
        ax.set_xlabel("$M_u$ sagging (GN m)")
    axs[0].set_ylabel("Probability density"); axs[0].legend(fontsize=6.5)
    fig.tight_layout(); save(fig, "Fig06_histograms")


# ---------------- Fig 7: beta vs Lc and vs age ---------------------------------------
def rel(block="base", mode="sag", fe=0.5, age=None, Lc=None):
    return [r for r in S["rel"] if r["block"] == block and r["mode"] == mode and abs(r["f_env"] - fe) < 1e-9
            and (age is None or float(r["age"]) == float(age)) and (Lc is None or float(r["Lc"]) == float(Lc))]


def ref_beta(case, mode, fe):
    return [r["beta"] for r in S["ref"] if r["case"] == case and r["mode"] == mode and abs(r["f_env"] - fe) < 1e-9][0]


def fig07():
    fig, axs = plt.subplots(2, 2, figsize=(W2, 4.6))
    for j, mode in enumerate(("sag", "hog")):
        ax = axs[0, j]
        for T, c in zip((10, 15, 20, 25, 30), COL):
            r = sorted(rel("base", mode, 0.5, age=T), key=lambda x: float(x["Lc"]))
            ax.plot([lcpos(q["Lc"]) for q in r], [q["beta_is"] for q in r], "o-", ms=3, lw=1, color=c, label=f"{T} y")
            ax.plot([lcpos(q["Lc"]) for q in r], [q["beta_form"] for q in r], "x", ms=3, color=c)
        ax.axhline(S["cfg"]["BETA_T"] if not isinstance(S["cfg"]["BETA_T"], str) else 3.09, color="k", ls="--", lw=0.8)
        ax.axhline(ref_beta("csr_net", mode, 0.5), color="grey", ls=":", lw=1)
        setx(ax); ax.set_ylabel("Annual $\\beta$ (GoG, $f_{env}$ = 0.5)")
        ax.set_title(f"({'AB'[j]}) {'Sagging' if mode=='sag' else 'Hogging'}", loc="left", fontweight="bold")
        ax = axs[1, j]
        for Lc, c in zip((0.0, 2.0, 10.0, np.inf), (COL[0], COL[1], COL[3], COL[4])):
            r = sorted(rel("base", mode, 0.5, Lc=Lc), key=lambda x: float(x["age"]))
            ax.plot([float(q["age"]) for q in r], [q["beta_is"] for q in r], "o-", ms=3, lw=1, color=c,
                    label=f"$L_c$ = {LCLAB[LCS.index(Lc)]} m")
            r1 = sorted(rel("base", mode, 1.0, Lc=Lc), key=lambda x: float(x["age"]))
            ax.plot([float(q["age"]) for q in r1], [q["beta_is"] for q in r1], "--", lw=0.8, color=c)
        ax.axhline(3.09, color="k", ls="--", lw=0.8)
        ax.set_xlabel("Service age (years)"); ax.set_ylabel("Annual $\\beta$")
        ax.set_title(f"({'CD'[j]}) {'Sagging' if mode=='sag' else 'Hogging'}; solid GoG, dashed unrestricted",
                     loc="left", fontweight="bold", fontsize=8)
    axs[0, 0].legend(fontsize=6.5, ncol=3, loc="lower left", bbox_to_anchor=(0.0, 0.0)); axs[1, 0].legend(fontsize=6.5)
    for ax in axs[0]:
        ax.set_ylim(bottom=1.5)
    fig.tight_layout(); save(fig, "Fig07_beta")


# ---------------- Fig 8: non-conservativeness map ------------------------------------
def fig08():
    # y axis: mean wastage / tc, combining rule-referenced (Set A) and age-referenced cases
    levels = [("A", 0.1), ("age", 10), ("A", 0.2), ("A", 0.3), ("age", 15), ("A", 0.5), ("age", 20), ("age", 25), ("age", 30)]
    frac = [l if b == "A" else (l - 7.5) / 17.5 for b, l in levels]
    lab = [f"{f:.2f}" + (f" ({l} y)" if b == "age" else "") for (b, l), f in zip(levels, frac)]
    fig, axs = plt.subplots(1, 2, figsize=(W2, 3.8))
    for ax, mode, lb in zip(axs, ("sag", "hog"), "AB"):
        R = np.zeros((len(levels), len(LCS)))
        for i, (bs, lv) in enumerate(levels):
            for j, Lc in enumerate(LCS):
                R[i, j] = np.percentile(samples("base", bs, lv, mode, Lc), 5) / CSR[mode]
        ax.pcolormesh(np.arange(len(LCS) + 1), np.arange(len(levels) + 1), R, cmap="RdBu", vmin=0.6, vmax=1.4)
        ax.contour(np.arange(len(LCS)) + 0.5, np.arange(len(levels)) + 0.5, R, levels=[1.0], colors="k", linewidths=1.2)
        for i in range(len(levels)):
            for j in range(len(LCS)):
                dark = R[i, j] < 0.88            # dark-red cells: white bold label, otherwise black
                ax.text(j + 0.5, i + 0.5, f"{R[i,j]:.2f}", ha="center", va="center", fontsize=6.5,
                        color="#FFFFFF" if dark else "#000000", fontweight="bold" if dark else "normal")
        ax.set_xticks(np.arange(len(LCS)) + 0.5); ax.set_xticklabels(LCLAB); ax.set_xlabel("$L_c$ (m)")
        ax.set_yticks(np.arange(len(levels)) + 0.5); ax.set_yticklabels(lab, fontsize=6.5)
        ax.set_ylabel("Mean wastage $\\bar d/t_c$ (service age)")
        ax.set_title(f"({lb}) $M_{{u,5\\%}}/M_{{u,CSR}}$, {'sagging' if mode=='sag' else 'hogging'}",
                     loc="left", fontweight="bold", fontsize=8)
    fig.tight_layout(); save(fig, "Fig08_nonconservative_map")


# ---------------- Fig 9: collapse sequence -------------------------------------------
def fig09():
    fig, axs = plt.subplots(2, 2, figsize=(W2, 4.0))
    for i, mode in enumerate(("sag", "hog")):
        for j, which in enumerate(("worst", "best")):
            ax = axs[i, j]; q = X["seq"][mode][which]
            f = np.array(q["first"]); Ku = q["Ku"]
            r = np.where(f > 0, f / Ku, np.nan)
            ok = ~np.isnan(r) & (r <= 1.0)
            ax.scatter(sec["y"][~ok] / 1e3, sec["z"][~ok] / 1e3, s=5, c="lightgrey")
            sc = ax.scatter(sec["y"][ok] / 1e3, sec["z"][ok] / 1e3, s=9, c=r[ok], cmap="viridis", vmin=0.8, vmax=1.0)
            ax.set_aspect("equal")
            ax.set_title(f"({'ABCD'[2*i+j]}) {'Sagging' if mode=='sag' else 'Hogging'}, {which}: "
                         f"$M_u$ = {q['Mu']/1e12:.2f} GN m", loc="left", fontweight="bold", fontsize=8)
            if i == 1: ax.set_xlabel("y (m)")
            if j == 0: ax.set_ylabel("z (m)")
    cb = fig.colorbar(sc, ax=axs, shrink=0.7); cb.set_label("Curvature at element failure / $\\kappa_u$")
    save(fig, "Fig09_collapse_sequence")


# ---------------- Fig 10: patch ------------------------------------------------------
def fig10():
    fig, ax = plt.subplots(figsize=(W1, 2.5))
    sty = {"deck_centre": ("o", "Deck, centre (sag)"), "deck_side": ("s", "Deck, near sheer (sag)"),
           "sheerstrake": ("^", "Sheer strake (sag)"), "bottom_centre": ("D", "Bottom, centre (hog)")}
    for reg, (mk, lab) in sty.items():
        p = [q for q in X["patch"] if q["region"] == reg and q["k_in"] == 2.0]
        ax.plot([q["width"] for q in p], [q["ratio"] for q in p], marker=mk, ms=3.5, lw=1, label=lab)
    ax.axhline(1, color="k", lw=0.6)
    ax.set_xscale("log"); ax.set_xlabel("Patch girth width (m)"); ax.set_ylabel("$M_u$(patch) / $M_u$(uniform)")
    ax.legend(fontsize=6.5); fig.tight_layout(); save(fig, "Fig10_patch")


# ---------------- Appendix figures ---------------------------------------------------
def figA():
    from hgrf import benchmarks
    k_, m_, _, _ = smith.curve(benchmarks.mst3(), mode="sag", nstep=500, dk=0.006)
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.6))
    ax = axs[0]
    ax.plot(k_ * 1e3, m_ / 1e8, "k-", lw=1.1, label="Present Smith (CSR LES)")
    ax.axhline(5.88, color="C3", ls="--", lw=1, label="Test $M_u$ (Nishihara MST-3)")
    ax.axhline(5.74, color="C0", ls=":", lw=1, label="NLFEM $M_u$ (Shi et al.)")
    ax.set_xlabel("Curvature (1/m)"); ax.set_ylabel("Bending moment (10$^8$ N mm)")
    ax.set_title("(A) Validation, MST-3 box girder", loc="left", fontweight="bold"); ax.legend(fontsize=6.5, loc="lower right")
    ax = axs[1]; m = np.load("results/stage2_mc_convergence.npz")
    for k, ls in zip(m.files, ["-", "--", "-.", ":"]):
        x = m[k]; n = np.arange(1, len(x) + 1); rm = np.cumsum(x) / n
        rs = np.array([x[:i].std() for i in range(2, len(x) + 1, 20)])
        ax.plot(n, rm / rm[-1], ls, lw=1, label=k.replace("_Lc", ", $L_c$=").replace("inf", "∞") + " m")
    ax.set_xscale("log"); ax.set_ylim(0.97, 1.03); ax.axvline(2000, color="grey", lw=0.6)
    ax.set_xlabel("Number of realisations"); ax.set_ylabel("Running mean / final mean")
    ax.set_title("(B) Monte Carlo convergence", loc="left", fontweight="bold"); ax.legend(fontsize=6.5)
    fig.tight_layout(); save(fig, "FigA1_validation_convergence")


if __name__ == "__main__":
    for f in (fig01, fig02, fig03, fig04_05, fig06, fig07, fig08, fig09, fig10, figA):
        f(); print("ok", f.__name__, flush=True)
