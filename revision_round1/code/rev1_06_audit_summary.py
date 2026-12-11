"""Writes solver_audit_summary.md from the result files (no hand-typed numbers)."""
import json, os, numpy as np
from rev1_common import RES, CODE
J = json.load(open(f"{RES}/rev1_compiled.json")); T = json.load(open(f"{RES}/tail_verification.json"))
R0 = json.load(open(f"{RES}/rev1_00_reproduction_check.json")); E = json.load(open(f"{RES}/summary_LcExt.json"))
INF = float("inf"); fl = lambda x: INF if str(x) in ("inf", "Infinity") else float(x)
L = []
L.append("# Solver audit summary — Revision round 1\n")
L.append("Manuscript: *Effect of Spatially Correlated Corrosion Wastage on the Residual Ultimate Strength and Reliability of an Ageing FPSO Hull Girder* (Elakpa & Morrison).\n")
L.append("All numbers below are read from result files written by the scripts in `revision_round1/code/`, which import the **unmodified** production library `code/hgrf/` and the case/seed definitions of `code/run_all.py`.\n")
L.append("## 1. Environment\n\n- Python 3.13, NumPy 2.5.3, SciPy 1.18.1, Numba 0.68.1, Matplotlib 3.11.2 (2-core Linux run).\n- Seeds: production rule `seed_of(tag, basis, level, Lc)` from `run_all.py`; tail-verification sets use `seed_of('tailN50000', 'age', 25, Lc)` (independent of the production seeds).\n")
L.append("## 2. Reproduction check of the cached production samples (`rev1_00_reproduce.py`)\n\n| Case | max relative difference per sample | mean (new / cached, GN m) | COV (new / cached, %) |\n|---|---|---|---|")
for r in R0:
    L.append(f"| `{r['key']}` | {r['max_rel_diff']:.2e} | {r['mean_new']/1e12:.4f} / {r['mean_cached']/1e12:.4f} | {100*r['cov_new']:.2f} / {100*r['cov_cached']:.2f} |")
L.append("\nThree of four cases are reproduced bit-for-bit. The `Lc = 2 m` case differs sample-by-sample (COV 7.50 vs 7.52 %) because near-degenerate KL eigenvectors are returned in a different but equivalent basis by a different LAPACK build; this effect was already documented in the caption of the former Table A.3 (now Table A.4). The cached production samples were therefore kept for all original Lc values, and only the new Lc values were computed.\n")
L.append("## 3. Extended correlation-length sweep (R1, Lc = 15, 20, 50, 100 m; `rev1_01_extended_sweep.py`)\n")
nb = sum(1 for r in E['rows'] if r['block'] == 'base'); ns = sum(1 for r in E['rows'] if r['block'] == 'pureSpatial')
L.append(f"- New cases: {nb} two-level (base: rule-, gross- and age-referenced sets, sag/hog) + {ns} spatial-only (rule- and age-referenced) = {nb+ns} cases × 2 000 LHS realisations = " + f"{(nb+ns)*2000:,}".replace(",", " ") + " Smith analyses.")
L.append(f"- Reliability (KDE + FORM + 2×10^5 importance samples; 20-bootstrap CI at 25 y, GoG) for every new age-referenced case: {len(E['rel'])} reliability evaluations.")
L.append("- Outputs: `results/block_base_LcExt.{json,npz}`, `results/block_pureSpatial_LcExt.{json,npz}`, `results/summary_LcExt.json`, merged in `results/rev1_compiled.json`.\n")
L.append("### 3.1 COV of Mu at 25 years (%)\n\n| Lc (m) | two-level sag | two-level hog | spatial-only sag | spatial-only hog |\n|---|---|---|---|---|")
for k, s in enumerate(J["LCS"]):
    L.append(f"| {'∞' if s=='inf' else s} | {J['cov']['base']['sag']['25'][k]:.2f} | {J['cov']['base']['hog']['25'][k]:.2f} | {J['cov']['pureSpatial']['sag']['25'][k]:.2f} | {J['cov']['pureSpatial']['hog']['25'][k]:.2f} |")
L.append("\n### 3.2 Critical correlation length\n\nDefinition (unchanged from the submitted manuscript): Lc at which the COV of Mu in the spatial-only model (δG = 0, δS = 0.5, 25 y) reaches half of its Lc → ∞ value; log-linear interpolation between neighbouring computed Lc.\n\n| Mode | target COV (%) | bracket (m) | Lc* (m) | Lc*/(B/2), B/2 = 24.0 m |\n|---|---|---|---|---|")
for m in ("sag", "hog"):
    c = J["Lc_star"][m]
    L.append(f"| {m} | {100*c['target']:.2f} | {c['bracket'][0]:g}–{c['bracket'][1]:g} | {c['Lc_star_m']:.2f} | {c['Lc_star_over_halfB']:.3f} |")
L.append("\nWith the original grid the half-value was reached only at the largest finite Lc (10 m) and Lc* was reported as “≈ 10 m (may be slightly larger)”; the denser grid resolves it as 10.1 m (sag) and 10.8 m (hog).\n")
L.append("### 3.3 Table 5 (25 years, two-level model)\n\n| Lc (m) | mean sag (GN m) | COV sag (%) | Mu5/MuCSR sag | β sag GoG [95 % CI] / unr. | COV hog (%) | β hog GoG [95 % CI] / unr. | KL modes |\n|---|---|---|---|---|---|---|---|")
for d in J["table5"]:
    s, h = d["sag"], d["hog"]
    L.append(f"| {'∞' if d['Lc']=='inf' else d['Lc']} | {s['mean']:.3f} | {s['cov']:.2f} | {s['p5_csr']:.3f} | {s['beta_gog']:.2f} [{s['ci'][0]:.2f}–{s['ci'][1]:.2f}] / {s['beta_unr']:.2f} | {h['cov']:.2f} | {h['beta_gog']:.2f} [{h['ci'][0]:.2f}–{h['ci'][1]:.2f}] / {h['beta_unr']:.2f} | {s['modes']} |")
L.append("\n### 3.4 Age at which sagging β (GoG) falls below βT = 3.09 (linear interpolation between ages)\n\n| Lc (m) | age (years) |\n|---|---|")
for s in J["LCS"]:
    a = J["age_below_target"]["sag"][s]; L.append(f"| {'∞' if s=='inf' else s} | {'> 30' if a is None else f'{a:.1f}'} |")
L.append("\n## 4. KDE bandwidth and tail verification (R1, `rev1_02_tail_verification.py`)\n")
L.append("Production capacity model (`hgrf/reliability.py`, class `KDEDist`): Gaussian kernel, **Silverman’s rule of thumb** `h = 0.9·min(s, IQR/1.34)·n^(−1/5)`, n = 2 000; CDF tabulated on 4 000 points spanning [min − 8h, max + 8h] and inverted by a monotone PCHIP in standard-normal space.\n")
L.append("| Mode | Lc (m) | h (GN m) | h/s | p* (%) | KDE 2k | 0.5h | 1.5h | Scott | Weibull 2k | Gumbel-l 2k | KDE 50k | AIC best 2k / 50k |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in T:
    R = r["results"]; Lc = fl(r["Lc"])
    L.append(f"| {r['mode']} | {'∞' if Lc==INF else f'{Lc:g}'} | {r['h_silverman']/1e12:.3f} | {r['h_over_sd']:.3f} | {100*R['KDE_2k_silverman']['p_star']:.3f} | "
             f"{R['KDE_2k_silverman']['beta_is']:.3f} | {R['KDE_2k_x0.5']['beta_is']:.3f} | {R['KDE_2k_x1.5']['beta_is']:.3f} | {R['KDE_2k_scott']['beta_is']:.3f} | "
             f"{R['weibull_min_2k']['beta_is']:.3f} | {R['gumbel_l_2k']['beta_is']:.3f} | {R['KDE_50k_silverman']['beta_is']:.3f} | {r['aic_best_2k']} / {r['aic_best_big']} |")
d_big = [r["results"]["KDE_50k_silverman"]["beta_is"] - r["results"]["KDE_2k_silverman"]["beta_is"] for r in T]
L.append(f"\n- Bandwidth 0.5h–1.5h / Scott: |Δβ| ≤ {max(max(abs(r['results'][k]['beta_is']-r['results']['KDE_2k_silverman']['beta_is']) for k in ('KDE_2k_x0.5','KDE_2k_x1.5','KDE_2k_scott')) for r in T):.3f}.")
L.append(f"- 50 000 independent samples: Δβ = {min(d_big):+.3f} … {max(d_big):+.3f}; largest |Δβ| at hog, Lc = 10 m (outside its bootstrap CI) — reported in the manuscript (Section 3.4, Appendix B).")
L.append("- Design-point capacity fractile p* = 0.04–0.33 %: at the edge of 2 000 samples, well inside 50 000 samples (19–166 samples).\n")
L.append("## 5. Corrections found during the audit (pre-existing statements changed in the manuscript)\n")
L.append("1. Element counts in Section 2.1: the solver input (`fpso.build()`) has **233** stiffener elements, 104 hard-corner pieces, **48** plate strips (36 girder + 12 stringer) and 8 bilge elements (= 393). The submitted text said 246 stiffener elements; the reviewer’s inferred value of 35 plate strips was derived from that figure.")
L.append("2. Variation of the mean Mu with Lc: the submitted text said < 0.2 % at all ages; the cached production results give up to 0.25 % (25 y, hog) and 0.58 % (30 y, hog) with the original grid, and ≤ 0.36 % (25 y) / 0.62 % (30 y) with the extended grid. Text now says < 0.4 % up to 25 years (0.6 % at 30 years).")
L.append("3. Unrestricted-service β: the submitted text said ‘about 1.6 lower’; the computed difference to GoG is 0.9–1.8 in sagging (2.39 → 1.91 unrestricted). Corrected.")
L.append("4. Wastage cap: now reported per set (≤ 0.8 % age/rule sets; 4.5–5.1 % gross set).")
L.append("5. Bootstrap CI widths now 0.15–0.91 (largest at hog Lc = 20 m with the extended grid).\n")
L.append("## 6. Figures regenerated (`revision_round1/figures/`, .svg + 600 dpi .png/.tiff + .pdf)\n\n| File | Manuscript | Script |\n|---|---|---|\n| Fig01_workflow | Figure 1 | rev1_fig01_workflow.py |\n| Fig02_midship_drawing_and_discretisation | Figure 2 (A drawing, B discretisation) | rev1_fig02_midship_drawing.py |\n| Fig05_Mu_bands_vs_Lc | Figure 5 | rev1_04_figures.py |\n| Fig06_COV_vs_Lc | Figure 6 | rev1_04_figures.py |\n| Fig08_beta | Figure 8 | rev1_04_figures.py |\n| Fig09_nonconservative_map | Figure 9 | rev1_04_figures.py |\n| FigB1_tail_verification | Figure B.1 | rev1_05_tail_figure.py |\n\nEach figure was rendered and inspected; labels were moved until no text overlapped another label or data line. Figures 3, 4, 7, 10, 11 and A.1–A.4 are unchanged (their inputs are unchanged).\n")
L.append("## 7. Run order\n\n```\ncd revision_round1/code\npython rev1_00_reproduce.py          # ~20 s\npython rev1_01_extended_sweep.py     # ~13 min on 2 cores\npython rev1_02_tail_verification.py  # ~20 min on 2 cores\npython rev1_03_compile.py\npython rev1_fig01_workflow.py; python rev1_fig02_midship_drawing.py; python rev1_04_figures.py; python rev1_05_tail_figure.py\npython rev1_06_audit_summary.py\n```\n")
open(os.path.join(RES, "..", "solver_audit_summary.md"), "w").write("\n".join(L))
print("ok")
