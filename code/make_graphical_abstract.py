"""Graphical abstract (optional submission item) -> ../submission/07_Graphical_Abstract.(tiff|png|pdf)"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
sys.path.insert(0, ".")
from hgrf import fpso, rf
FONT = "Times New Roman" if any("Times New Roman" in f.name for f in font_manager.fontManager.ttflist) else "Liberation Serif"
plt.rcParams.update({"font.family": "serif", "font.serif": [FONT], "font.size": 9, "mathtext.fontset": "stix"})
S = json.load(open("results/summary.json"))
LCS = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, float("inf")]; X = [0.2, 0.5, 1, 2, 5, 10, 40]; LAB = ["0", "0.5", "1", "2", "5", "10", "∞"]
sec = fpso.build()
fig = plt.figure(figsize=(13.28 / 2.54 * 2, 5.31 / 2.54 * 2))
gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.35, left=0.04, right=0.98, top=0.82, bottom=0.18)
ax = fig.add_subplot(gs[0])
d, _ = rf.hierarchical_wastage(sec["tc"], sec["y"], sec["z"], 10.0, 1, 99, 0.0, 0.4, sec["tp"])
sc = ax.scatter(sec["y"] / 1e3, sec["z"] / 1e3, c=d[0] / sec["tc"], s=8, cmap="magma_r", vmin=0.3, vmax=2.0)
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_visible(False)
ax.set_title("Correlated corrosion field on an FPSO\nmidship section → Smith collapse (CSR)", fontsize=10)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.06, pad=0.04); cb.set_label("local / mean wastage", fontsize=8)
def rows(block, m):
    return sorted([r for r in S["rows"] if r["block"] == block and r["basis"] == "age" and float(r["level"]) == 25 and r["mode"] == m], key=lambda r: float(r["Lc"]))
ax = fig.add_subplot(gs[1])
ax.plot(X, [r["mean"] / S["intact"]["sag"] * 100 for r in rows("base", "sag")], "o-", color="#1b4f72", label="mean $M_u$ (% intact)")
ax2 = ax.twinx()
ax2.plot(X, [100 * r["cov"] for r in rows("base", "sag")], "s-", color="#c0392b", label="COV of $M_u$ (%)")
ax.set_xscale("log"); ax.set_xticks(X); ax.set_xticklabels(LAB); ax.minorticks_off()
ax.set_ylim(70, 90); ax2.set_ylim(0, 14)
ax.set_ylabel("Mean $M_u$ (% of intact)", color="#1b4f72"); ax2.set_ylabel("COV (%)", color="#c0392b")
ax.set_xlabel("Correlation length $L_c$ (m)"); ax.set_title("Mean unchanged,\nscatter grows with $L_c$", fontsize=10)
ax = fig.add_subplot(gs[2])
rr = sorted([r for r in S["rel"] if r["block"] == "base" and float(r["age"]) == 25 and r["mode"] == "sag" and r["f_env"] == 0.5], key=lambda r: float(r["Lc"]))
ax.plot(X, [r["beta_is"] for r in rr], "o-", color="#e67e22")
ax.axhline(3.09, color="k", ls="--", lw=0.8); ax.text(0.22, 3.15, "$β_T$ = 3.09", fontsize=8)
ax.set_xscale("log"); ax.set_xticks(X); ax.set_xticklabels(LAB); ax.minorticks_off()
ax.set_xlabel("Correlation length $L_c$ (m)"); ax.set_ylabel("Annual reliability index β")
ax.set_title("Uniform deduction hides the risk:\nβ 4.2 → 2.8 (25 y, sagging)", fontsize=10)
import os; os.makedirs("../submission", exist_ok=True)
fig.savefig("../submission/07_Graphical_Abstract.tiff", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig("../submission/07_Graphical_Abstract.png", dpi=150); fig.savefig("../submission/07_Graphical_Abstract.pdf")
print("ok")
