"""Compile production (original) + extended-sweep results into one table set used by the revised
figures, Table 5, Table A.2 and the manuscript text.  No number is typed by hand."""
import json, os, numpy as np
from rev1_common import RES, CODE
INF = float("inf")
f = lambda x: INF if str(x) in ("inf", "Infinity") else float(x)
S = json.load(open(os.path.join(CODE, "results", "summary.json")))
E = json.load(open(os.path.join(RES, "summary_LcExt.json")))
rows = S["rows"] + E["rows"]; rel = S["rel"] + E["rel"]
z1 = np.load(os.path.join(CODE, "results", "block_base.npz")); z2 = np.load(os.path.join(RES, "block_base_LcExt.npz"))
LCS = [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 20.0, 50.0, 100.0, INF]
CSR, INT = S["csr_net"], S["intact"]
def row(blk, basis, lev, m, L):
    r = [r for r in rows if r["block"] == blk and r["basis"] == basis and f(r["level"]) == float(lev) and r["mode"] == m and f(r["Lc"]) == L]
    assert len(r) == 1, (blk, basis, lev, m, L, len(r)); return r[0]
def relr(blk, age, m, L, fe):
    r = [r for r in rel if r["block"] == blk and f(r["age"]) == float(age) and r["mode"] == m and f(r["Lc"]) == L and r["f_env"] == fe]
    assert len(r) == 1, (blk, age, m, L, fe, len(r)); return r[0]
def smp(basis, lev, m, L):
    levs = {"A": {0.1: "0.1", 0.2: "0.2", 0.3: "0.3", 0.5: "0.5"}, "age": {T: str(T) for T in (10, 15, 20, 25, 30)}}
    k = f"base__{basis}__{levs[basis][lev]}__{m}__{L}"
    return (z1[k] if k in z1.files else z2[k]).astype(float)
out = dict(LCS=[str(L) for L in LCS], intact=INT, csr=CSR, loads=S["loads"])
# critical correlation length (same definition and interpolation as the original make_manuscript.crit, denser grid)
def crit(m):
    c = np.array([row("pureSpatial", "age", 25, m, L)["cov"] for L in LCS])
    tgt = 0.5 * c[-1]; xs = np.log10(LCS[1:-1]); cs = c[1:-1]
    for k in range(1, len(cs)):
        if cs[k] >= tgt > cs[k - 1]:
            return float(10 ** (xs[k-1] + (tgt - cs[k-1]) / (cs[k] - cs[k-1]) * (xs[k] - xs[k-1]))), c.tolist(), float(tgt), (LCS[k], LCS[k+1])
crit_ = {}
for m in ("sag", "hog"):
    L, c, t, br = crit(m)
    crit_[m] = dict(Lc_star_m=L, Lc_star_over_halfB=L / 24.0, cov_spatial=c, target=t, bracket=br)
out["Lc_star"] = crit_
# table 5 (25 y)
T5 = []
for L in LCS:
    d = dict(Lc=str(L))
    for m in ("sag", "hog"):
        r = row("base", "age", 25, m, L); x = smp("age", 25, m, L)
        g = relr("base", 25, m, L, 0.5); u = relr("base", 25, m, L, 1.0)
        d[m] = dict(mean=r["mean"] / 1e12, cov=100 * r["cov"], p5_csr=float(np.percentile(x, 5) / CSR[m]),
                    beta_gog=g["beta_is"], ci=g["beta_ci"], beta_unr=u["beta_is"], beta_form_gog=g["beta_form"],
                    is_cov=g["is_cov"], kde_h=g.get("kde_h"), alpha_Mu2=g["alpha"]["Mu"] ** 2,
                    modes=r["modes"], energy=r["energy"], capped=r["capped"], fit=g["fit"],
                    ratio_unif=r["mean"] / r["Mu_uniform_mean"])
        for fe in (0.4, 0.6):
            d[m][f"beta_fe{fe}"] = relr("base", 25, m, L, fe)["beta_is"]
    T5.append(d)
out["table5"] = T5
# COV curves
out["cov"] = {blk: {m: {str(T): [100 * row(blk, "age", T, m, L)["cov"] for L in LCS] for T in (10, 15, 20, 25, 30)} for m in ("sag", "hog")}
              for blk in ("base", "pureSpatial")}
LC5 = [0.0, 1.0, 2.0, 5.0, INF]
out["cov_dS"] = {blk: {m: [100 * row(blk, "age", 25, m, L)["cov"] for L in LC5] for m in ("sag", "hog")} for blk in ("dS0.2", "dS0.6")} if any(r["block"] == "dS0.2" for r in rows) else None
# bands (age)
out["bands"] = {m: {str(T): dict(mean=[row("base", "age", T, m, L)["mean"] / INT[m] for L in LCS],
                                q05=[float(np.percentile(smp("age", T, m, L), 5)) / INT[m] for L in LCS],
                                q95=[float(np.percentile(smp("age", T, m, L), 95)) / INT[m] for L in LCS],
                                unif=row("base", "age", T, m, 0.0)["Mu_uniform_mean"] / INT[m]) for T in (15, 20, 25, 30)} for m in ("sag", "hog")}
# beta curves
out["beta"] = {m: {str(T): dict(is_=[relr("base", T, m, L, 0.5)["beta_is"] for L in LCS], form=[relr("base", T, m, L, 0.5)["beta_form"] for L in LCS],
                                unr=[relr("base", T, m, L, 1.0)["beta_is"] for L in LCS]) for T in (10, 15, 20, 25, 30)} for m in ("sag", "hog")}
out["ref"] = S["ref"]
# map (rule set A + age set), rows sorted by mean wastage / tc
levels = [("A", 0.1, 0.10), ("age", 10, 0.142857), ("A", 0.2, 0.2), ("A", 0.3, 0.3), ("age", 15, 0.428571), ("A", 0.5, 0.5),
          ("age", 20, 0.714286), ("age", 25, 1.0), ("age", 30, 1.285714)]
out["map"] = {m: [[float(np.percentile(smp(b, l, m, L), 5) / CSR[m]) for L in LCS] for b, l, _ in levels] for m in ("sag", "hog")}
out["map_rows"] = [dict(basis=b, level=l, d_over_tc=w) for b, l, w in levels]
# ages below target
def first_age_below(m, L, fe=0.5, bt=3.09):
    ages = [10, 15, 20, 25, 30]; b = [relr("base", a, m, L, fe)["beta_is"] for a in ages]
    for k in range(1, 5):
        if b[k] < bt <= b[k-1]:
            return ages[k-1] + (b[k-1] - bt) / (b[k-1] - b[k]) * (ages[k] - ages[k-1])
    return None if b[-1] >= bt else ages[0]
out["age_below_target"] = {m: {str(L): first_age_below(m, L) for L in LCS} for m in ("sag", "hog")}
# KDE bandwidths of production reliability models (25 y)
from hgrf import reliability as rl
out["kde_h"] = {m: {str(L): dict(h=rl.KDEDist(smp("age", 25, m, L)).h / 1e12,
                                  sd=float(smp("age", 25, m, L).std(ddof=1)) / 1e12) for L in LCS} for m in ("sag", "hog")}
json.dump(out, open(os.path.join(RES, "rev1_compiled.json"), "w"), indent=1, default=float)
print(json.dumps(crit_, indent=1, default=float))
print("age_below_target", out["age_below_target"])
for d in T5: print(d["Lc"], {m: (round(d[m]["mean"], 2), round(d[m]["cov"], 1), round(d[m]["p5_csr"], 3), round(d[m]["beta_gog"], 2), [round(c, 2) for c in d[m]["ci"]], round(d[m]["beta_unr"], 2), d[m]["modes"]) for m in ("sag", "hog")})
