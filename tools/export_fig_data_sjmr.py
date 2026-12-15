"""Export every quantity plotted in the SJMR manuscript figures to one MATLAB file, so that
matlab/sjmr/make_figures_sjmr.m can regenerate all figures in MATLAB alone.
Mirrors code/make_figures.py exactly (same result files, same seeds, same Smith-curve settings).
usage:  python tools/export_fig_data_sjmr.py      (run after code/run_all.py, stage2_checks.py and analyses_extra.py)"""
import json, sys, os, pathlib
import numpy as np
from scipy.io import savemat
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]
os.chdir(ROOT / "code"); sys.path.insert(0, str(ROOT / "code"))
from hgrf import fpso, rf, smith, benchmarks
from hgrf import reliability as rl

S = json.load(open("results/summary.json")); X = json.load(open("results/extra.json"))
MC = np.load("results/mc_samples.npz"); sec = fpso.build()
INT = S["intact"]; CSR = S["csr_net"]
LCS = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, np.inf]
D = {}
LXMAP = {0.0: 0.2, 0.5: 0.5, 1.0: 1.0, 2.0: 2.0, 5.0: 5.0, 10.0: 10.0, np.inf: 40.0}
xpos = lambda r: np.array([LXMAP[float(x["Lc"])] for x in r])

def rows(block, basis, mode, level):
    return sorted([x for x in S["rows"] if x["block"] == block and x["basis"] == basis and x["mode"] == mode
                   and float(x["level"]) == float(level)], key=lambda x: float(x["Lc"]))

def smp(block, basis, level, mode, Lc):
    return MC[f"{block}__{basis}__{level}__{mode}__{Lc}"].astype(float)

def rel(block, mode, fe, age=None, Lc=None):
    return [r for r in S["rel"] if r["block"] == block and r["mode"] == mode and abs(r["f_env"] - fe) < 1e-9
            and (age is None or float(r["age"]) == float(age)) and (Lc is None or float(r["Lc"]) == float(Lc))]

# ---- common
D["Lc"] = np.array(LCS); D["intact"] = {"sag": INT["sag"], "hog": INT["hog"]}; D["csr"] = {"sag": CSR["sag"], "hog": CSR["hog"]}
groups = ["deck", "bottom", "innerbottom", "side", "innerside", "clbhd", "girder", "stringer", "bilge", "corner"]
D["sec"] = {"y": sec["y"] / 1e3, "z": sec["z"] / 1e3, "tc": sec["tc"],
            "gid": np.array([groups.index(t) + 1 if t in groups else 0 for t in sec["tag"]], float)}
D["groups"] = np.array(groups, dtype=object)
cm = lambda n, k=256: plt.get_cmap(n)(np.linspace(0, 1, k))[:, :3]
D["cmap"] = {"magma_r": cm("magma_r"), "viridis": cm("viridis"), "RdBu": cm("RdBu"), "tab10": cm("tab10", 10)}

# ---- Fig 3 (old 2): realisations
m = sec["tc"] * 1.0; R = {}
for Lc, nm in ((0.5, "L05"), (2.0, "L2"), (10.0, "L10")):
    d, _ = rf.hierarchical_wastage(m, sec["y"], sec["z"], Lc, 1, 99, 0.0, 0.4, sec["tp"]); R[nm] = d[0] / m
D["real"] = R

# ---- Fig 4 (old 3): moment-curvature
MK = {}
for mode in ("hog", "sag"):
    q = {}
    for nm, d in (("intact", None), ("net", 0.5 * sec["tc"]), ("unif25", sec["tc"]), ("worst", np.array(X["seq"][mode]["d_worst"]))):
        k, mm, Mu, Ku = smith.curve(sec, d, mode=mode, nstep=160, dk=0.02)
        q[nm] = {"k": np.asarray(k, float), "M": np.asarray(mm, float)}
    MK[mode] = q
D["mk"] = MK

# ---- Fig 5 (old 4): bands ; Fig 6 (old 5): COV
B = {}
for mode in ("sag", "hog"):
    q = {}
    for T in (15, 20, 25, 30):
        r = rows("base", "age", mode, T)
        q[f"T{T}"] = {"mean": np.array([x["mean"] for x in r]) / INT[mode],
                      "q05": np.array([np.percentile(smp("base", "age", T, mode, x["Lc"]), 5) for x in r]) / INT[mode],
                      "q95": np.array([np.percentile(smp("base", "age", T, mode, x["Lc"]), 95) for x in r]) / INT[mode],
                      "unif": r[0]["Mu_uniform_mean"] / INT[mode], "x": xpos(r)}
    B[mode] = q
D["bands"] = B
CV = {}
for mode in ("sag", "hog"):
    q = {}
    for blk in ("base", "pureSpatial"):
        for T in (15, 25):
            r = rows(blk, "age", mode, T); q[f"{blk}_T{T}"] = 100 * np.array([x["cov"] for x in r]); q[f"{blk}_T{T}_x"] = xpos(r)
    for blk in ("dS0.2", "dS0.6"):
        r = rows(blk, "age", mode, 25); q[blk.replace(".", "")] = 100 * np.array([x["cov"] for x in r]); q[blk.replace(".", "") + "_x"] = xpos(r)
    CV[mode] = q
D["cov"] = CV

# ---- Fig 7 (old 6): histograms + fits
H = {}
for Lc, nm in ((0.0, "L0"), (2.0, "L2"), (np.inf, "Linf")):
    x = smp("base", "age", 25, "sag", Lc) / 1e12
    best, fits = rl.fit_mu(x); g = np.linspace(x.min(), x.max(), 300)
    q = {"x": x, "g": g, "best": best}
    for fam in ("normal", "lognormal", "weibull_min", "gumbel_l"):
        q[fam] = fits[fam]["dist"].pdf(g) if fam in fits else np.full_like(g, np.nan)
    H[nm] = q
D["hist"] = H

# ---- Fig 8 (old 7): reliability
BT = {}
for mode in ("sag", "hog"):
    q = {}
    for T in (10, 15, 20, 25, 30):
        r = sorted(rel("base", mode, 0.5, age=T), key=lambda x: float(x["Lc"]))
        q[f"T{T}_is"] = np.array([x["beta_is"] for x in r]); q[f"T{T}_form"] = np.array([x["beta_form"] for x in r]); q[f"T{T}_x"] = xpos(r)
    for Lc, nm in ((0.0, "L0"), (2.0, "L2"), (10.0, "L10"), (np.inf, "Linf")):
        for fe, fn in ((0.5, "gog"), (1.0, "unr")):
            r = sorted(rel("base", mode, fe, Lc=Lc), key=lambda x: float(x["age"]))
            q[f"{nm}_{fn}_age"] = np.array([float(x["age"]) for x in r]); q[f"{nm}_{fn}"] = np.array([x["beta_is"] for x in r])
    q["ref_csr"] = [r["beta"] for r in S["ref"] if r["case"] == "csr_net" and r["mode"] == mode and abs(r["f_env"] - 0.5) < 1e-9][0]
    BT[mode] = q
bt = S["cfg"]["BETA_T"]; D["beta"] = BT; D["beta_T"] = bt if not isinstance(bt, str) else 3.09

# ---- Fig 9 (old 8): non-conservativeness map
levels = [("A", 0.1), ("age", 10), ("A", 0.2), ("A", 0.3), ("age", 15), ("A", 0.5), ("age", 20), ("age", 25), ("age", 30)]
frac = [l if b == "A" else (l - 7.5) / 17.5 for b, l in levels]
D["map"] = {"ylab": np.array([f"{f:.2f}" + (f" ({l} y)" if b == "age" else "") for (b, l), f in zip(levels, frac)], dtype=object)}
for mode in ("sag", "hog"):
    D["map"][mode] = np.array([[np.percentile(smp("base", bs, lv, mode, Lc), 5) / CSR[mode] for Lc in LCS] for bs, lv in levels])

# ---- Fig 10 (old 9): collapse sequence
SQ = {}
for mode in ("sag", "hog"):
    SQ[mode] = {w: {"first": np.array(X["seq"][mode][w]["first"], float), "Ku": X["seq"][mode][w]["Ku"],
                    "Mu": X["seq"][mode][w]["Mu"]} for w in ("worst", "best")}
D["seq"] = SQ

# ---- Fig 11 (old 10): patch
PT = {}
for reg in ("deck_centre", "deck_side", "sheerstrake", "bottom_centre"):
    p = [q for q in X["patch"] if q["region"] == reg and q["k_in"] == 2.0]
    PT[reg] = {"w": np.array([q["width"] for q in p]), "r": np.array([q["ratio"] for q in p])}
D["patch"] = PT

# ---- Fig A.1
k_, m_, _, _ = smith.curve(benchmarks.mst3(), mode="sag", nstep=500, dk=0.006)
cv = np.load("results/stage2_mc_convergence.npz"); CONV = {"keys": np.array(cv.files, dtype=object)}
for i, k in enumerate(cv.files):
    x = cv[k]; n = np.arange(1, len(x) + 1); rm = np.cumsum(x) / n
    CONV[f"c{i+1}"] = rm / rm[-1]
D["A1"] = {"k": np.asarray(k_) * 1e3, "M": np.asarray(m_) / 1e8, "test": 5.88, "nlfem": 5.74, "conv": CONV}

out = pathlib.Path(os.environ.get("FIG_DATA_OUT", ROOT / "matlab" / "sjmr" / "fig_data_sjmr.mat"))
savemat(out, D, long_field_names=True, do_compression=True, oned_as="column")
print("wrote", out, round(out.stat().st_size / 1e6, 2), "MB")
