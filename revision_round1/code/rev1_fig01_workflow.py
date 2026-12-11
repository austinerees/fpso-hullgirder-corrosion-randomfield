"""Figure 1 (revised): research workflow with harmonised notation and the revised section numbers."""
import os, json
from figstyle import plt, save
import matplotlib.patches as mp
from rev1_common import RES
OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
J = json.load(open(os.path.join(RES, "rev1_compiled.json"))); ls = J["Lc_star"]
fig = plt.figure(figsize=(7.4, 4.55)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")
cols = [("Inputs", "#2c5aa0", "#eef2f9"), ("Stochastic capacity model", "#2e7d32", "#edf5ee"),
        ("Statistics and reliability", "#b8661a", "#fcf3ea"), ("Decision outputs", "#a1262c", "#f8ecec")]
X = [1.0, 26.0, 51.0, 76.0]; W = 23.0
for (t, ec, fc), x in zip(cols, X):
    ax.text(x + W / 2, 60.2, t, ha="center", va="center", fontsize=9.5, fontweight="bold", color=ec)
    ax.plot([x, x + W], [58.4, 58.4], color=ec, lw=1.6)
def box(c, y, h, title, lines):
    t, ec, fc = cols[c]; x = X[c]
    ax.add_patch(mp.FancyBboxPatch((x, y), W, h, boxstyle="round,pad=0,rounding_size=0.8", fc=fc, ec=ec, lw=1.1))
    ax.text(x + W / 2, y + h - 1.9, title, ha="center", va="center", fontsize=8.2, fontweight="bold", color=ec)
    ax.text(x + W / 2, y + (h - 3.6) / 2, "\n".join(lines), ha="center", va="center", fontsize=7.1, linespacing=1.35)
    return (x, y, h)
H = 12.0
b_cor = box(0, 44.5, H, "Corrosion data (2.3)", [r"CSR corrosion addition $t_\mathrm{c}$ (Table 2)", r"mean wastage $d_\mathrm{m}(T)$, $T$ = 10–30 y", r"$\delta_\mathrm{G}$ = 0.3, $\delta_\mathrm{S}$ = 0.4 (literature-informed)"])
b_sec = box(0, 30.5, H, "Midship section (2.1)", ["generic Suezmax tanker-type FPSO", "393 Smith elements", "AH32/AH36 (Figure 2, Table 1)"])
b_rul = box(0, 16.5, H, "Rule reference (2.4)", [r"CSR net scantlings (0.5$t_\mathrm{c}$)", r"uniform deduction, same $d_\mathrm{m}$", "UR S7/S11 reference loads"])
b_wav = box(0, 2.5, H, "Wave climate (2.4)", ["annual Gumbel wave moment", r"$f_\mathrm{env}$ = 0.4–0.6 (GoG envelope)", r"$f_\mathrm{env}$ = 1.0 (unrestricted)"])
b_fld = box(1, 44.5, H, "Two-level wastage field (2.3)", [r"$d_i = d_{\mathrm{m},i}\,G\,S_i$ (lognormal)", r"KL expansion, $L_\mathrm{c}$ = 0 … 100 m, ∞", "LHS, 2 000 realisations per case"])
b_smi = box(1, 30.5, H, "Progressive collapse (2.2)", ["Smith method, CSR LES curves", "FE-calibrated LES variant (2.5)", r"$\to$ samples of $M_\mathrm{u}$"])
b_vv = box(1, 16.5, H, "Solver verification (2.5)", ["MST-3 test and shell FE", "CalculiX / code_aster panels", "Monte Carlo convergence"])
b_sta = box(2, 44.5, H, "Capacity statistics (3.3)", [r"mean, COV, 5 % fractile $M_\mathrm{u,5\%}$", "AIC fit: normal, lognormal,", "Weibull, left-skewed Gumbel"])
b_rel = box(2, 30.5, H, "Annual reliability (2.4, 3.4)", ["limit state with model and", "load uncertainties; FORM + IS", r"bootstrap 95 % CI of $\beta$"])
b_sen = box(2, 16.5, H, "Sensitivity checks (App. A, B)", [r"$\delta_\mathrm{S}$ = 0.2/0.6; spatial-only field;", "squared-exponential kernel;", "KDE tail checks (N = 50 000)"])
b_map = box(3, 44.5, H, "Non-conservatism map (3.5)", [r"$M_\mathrm{u,5\%}/M_\mathrm{u,CSR}$ vs", r"$d_\mathrm{m}/t_\mathrm{c}$ and $L_\mathrm{c}$", r"CSR unsafe from $d_\mathrm{m} \geq 0.3\,t_\mathrm{c}$"])
b_lcs = box(3, 30.5, H, "Critical correlation length (3.4)", [r"$\beta(L_\mathrm{c},T)$ vs $\beta_\mathrm{T}$ = 3.09",
             f"$L_\\mathrm{{c}}^*$ = {ls['sag']['Lc_star_m']:.1f}–{ls['hog']['Lc_star_m']:.1f} m",
             f"$L_\\mathrm{{c}}^*/(B/2)$ = {ls['sag']['Lc_star_over_halfB']:.2f}–{ls['hog']['Lc_star_over_halfB']:.2f}"])
b_lif = box(3, 16.5, H, "FPSO life extension (4.2)", [r"quantify $L_\mathrm{c}$ from gauging", r"records; use $M_\mathrm{u,5\%}$ in", "residual-strength checks"])
def arr(p, q, ls="-"):
    ax.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#333333", ls=ls, mutation_scale=9, shrinkA=0, shrinkB=0))
R = lambda b, f=0.5: (b[0] + W, b[1] + f * b[2]); L = lambda b, f=0.5: (b[0], b[1] + f * b[2])
T_ = lambda b: (b[0] + W / 2, b[1] + b[2]); B_ = lambda b: (b[0] + W / 2, b[1])
arr(R(b_cor), L(b_fld)); arr(R(b_sec), L(b_smi)); arr(B_(b_fld), T_(b_smi))
ax.annotate("", L(b_smi, 0.2), R(b_rul), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#333333", connectionstyle="angle,angleA=0,angleB=90,rad=0", mutation_scale=9))
arr(T_(b_vv), B_(b_smi), ls="--")
ax.annotate("", L(b_sta, 0.5), R(b_smi, 0.8), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#333333", connectionstyle="angle,angleA=0,angleB=90,rad=0", mutation_scale=9))
arr(B_(b_sta), T_(b_rel)); arr(T_(b_sen), B_(b_rel), ls="--")
ax.annotate("", L(b_rel, 0.25), R(b_wav), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#333333", connectionstyle="angle,angleA=0,angleB=90,rad=0", mutation_scale=9))
arr(R(b_sta), L(b_map)); arr(R(b_rel), L(b_lcs)); arr(B_(b_lcs), T_(b_lif))
save(fig, OUT, "Fig01_workflow")
print("ok")
