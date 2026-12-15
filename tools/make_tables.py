"""Write every results table of the manuscript (and the key in-text numbers) as CSV files,
read directly from the stored solver outputs.  No numbers are typed in by hand.

    python tools/make_tables.py            # -> tables/*.csv  (seconds; needs only numpy)

Sources
  Table 4, Table A.2 : code/results/stage2_checks.json            (code/stage2_checks.py)
  Table 5, Table A.1 : extended_analyses/results/rev1_compiled.json  (rev1_03_compile.py <- run_all.py + rev1_01)
  Table A.3          : matlab/results/tables/T_results_25y_R2024b.csv (matlab/analysis/run_tableA4_R2024b.m)
  Table A.4          : code/results/robust_kd1.00_sync.json, robust_kd0.75_sync.json (code/robustness_kd_sync.py)
  Table B.1          : extended_analyses/results/tail_verification.json + rev1_compiled.json (rev1_02_tail_verification.py)
  key_numbers.csv    : L_c*, ages at which beta < 3.09, CSR-conservatism map (rev1_compiled.json)
Tables 1-3 are model inputs; they are defined in code/hgrf/fpso.py (scantlings, t_c) and
code/hgrf/reliability.py (random variables) and are not computed results.
"""
import csv, json, os, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "tables"; OUT.mkdir(exist_ok=True)
INF = float("inf"); fl = lambda x: INF if str(x).lower() in ("inf", "infinity") else float(x)
lab = lambda L: "inf" if fl(L) == INF else f"{fl(L):g}"
J = json.load(open(ROOT / "extended_analyses/results/rev1_compiled.json"))
S2 = json.load(open(ROOT / "code/results/stage2_checks.json"))
TV = json.load(open(ROOT / "extended_analyses/results/tail_verification.json"))

def write(name, head, rows):
    with open(OUT / name, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(head); w.writerows(rows)
    print(f"{name:32s} {len(rows)} rows")

# ---- Table 4: verification and validation
v, s, m, c = S2["verify"], S2["sanity"], S2["mst3"], S2["mc_conv"]
disc = [abs(d["sag"] / S2["discretisation"][2]["sag"] - 1) for d in S2["discretisation"]]
write("Table4_verification.csv", ["check", "quantity", "result"], [
    ["Plastic limit", "Mu,EP/Mp - 1", f"{100*v['err_Mp']:.3f} %"],
    ["Elastic slope", "M/(EI kappa) at small kappa", f"{v['EIk_ratio_small_curv']:.4f}"],
    ["Zero wastage", "max |Mu/Mu,intact - 1|", f"{100*max(s['sag']['zero_wastage_maxrelerr'], s['hog']['zero_wastage_maxrelerr']):.1e} %"],
    ["Lc -> inf vs uniform", "max relative difference", f"{max(s['sag']['Lcinf_vs_uniform_maxrelerr'], s['hog']['Lcinf_vs_uniform_maxrelerr']):.1e}"],
    ["Discretisation", f"{S2['discretisation'][0]['N']}-{S2['discretisation'][-1]['N']} elements", f"max {100*max(disc):.3f} %"],
    ["MC sample size", "2000 vs 6000, max |d mean| / |d COV|",
     f"{100*max(abs(x['mean_6000']/x['mean_2000']-1) for x in c.values()):.2f} % / {100*max(abs(x['cov_6000']/x['cov_2000']-1) for x in c.values()):.1f} %"],
    ["Validation", "MST-3, Smith (CSR curves) Mu vs test", f"{100*m['err_test']:+.1f} %"],
] + [["Validation", f"MST-3, {r['model']} Mu vs test", f"{float(r['error_vs_test_pct']):+.1f} %"]
     for r in csv.DictReader(open(ROOT / "matlab/results/tables/T_validation_MST3.csv", encoding="utf-8"))
     if r["model"] in ("FE avg_rs3", "Smith FE panel curves")])
# ---- Table A.2: discretisation
write("TableA2_discretisation.csv", ["plate_strips", "bilge_elements", "elements", "Mu_sag_GNm", "Mu_hog_GNm"],
      [[d["nstrip"], d["nbilge"], d["N"], f"{d['sag']/1e12:.4f}", f"{d['hog']/1e12:.4f}"] for d in S2["discretisation"]])
# ---- Table A.1: KL truncation (Lc <= 10 m from stage2_checks, 15-100 m from the extended sweep)
kl = {}
for d in S2["kl"]: kl.setdefault(float(d["Lc"]), {})[d["kernel"]] = f"{d['modes']} ({100*d['energy']:.1f} %)"
for t in J["table5"]:
    L = fl(t["Lc"])
    if 10 < L < INF and "exp" not in kl.get(L, {}):
        kl.setdefault(L, {})["exp"] = f"{t['sag']['modes']} ({100*t['sag']['energy']:.1f} %)"
write("TableA1_KL_modes.csv", ["Lc_m", "exponential", "squared_exponential"],
      [[f"{L:g}", kl[L].get("exp", "-"), kl[L].get("sqexp", "-")] for L in sorted(kl)])
# ---- Table 5: 25-year statistics and reliability
r5 = []
for t in J["table5"]:
    row = [lab(t["Lc"])]
    for md in ("sag", "hog"):
        x = t[md]
        row += [f"{x['mean']:.2f}", f"{x['cov']:.1f}", f"{x['p5_csr']:.3f}", f"{x['beta_gog']:.2f}",
                f"{x['ci'][0]:.2f}-{x['ci'][1]:.2f}", f"{x['beta_unr']:.2f}", f"{x['beta_form_gog']:.2f}", f"{x['alpha_Mu2']:.2f}"]
    r5.append(row)
h = ["mean_GNm", "COV_pct", "Mu5_over_MuCSR", "beta_GoG_IS", "beta_GoG_CI95", "beta_unrestricted", "beta_GoG_FORM", "alpha_Mu_squared"]
write("Table5_25y_results.csv", ["Lc_m"] + [f"{m}_{k}" for m in ("sag", "hog") for k in h], r5)
# ---- Table A.3: FE-calibrated LES curves (MATLAB R2024b output, copied)
src = ROOT / "matlab/results/tables/T_results_25y_R2024b.csv"
rows = list(csv.reader(open(src, encoding="utf-8")))
write("TableA3_FE_calibrated_LES.csv", rows[0], rows[1:])
# ---- Table A.4: effective-width bias (KD = 0.75) vs CSR curves
K1 = json.load(open(ROOT / "code/results/robust_kd1.00_sync.json"))["cases"]
K7 = json.load(open(ROOT / "code/results/robust_kd0.75_sync.json"))["cases"]
ra = []
for a, b in zip(K1, K7):
    assert a["mode"] == b["mode"] and fl(a["Lc"]) == fl(b["Lc"])
    ra.append([a["mode"], lab(a["Lc"]), f"{a['mean']/a['uniform']:.3f}", f"{b['mean']/b['uniform']:.3f}",
               f"{100*a['cov']:.1f}", f"{100*b['cov']:.1f}", f"{a['p05_csr']:.3f}", f"{b['p05_csr']:.3f}",
               f"{a['beta_is']:.2f}", f"{b['beta_is']:.2f}"])
write("TableA4_effective_width_bias.csv", ["mode", "Lc_m", "ratio_CSR", "ratio_KD", "COV_CSR_pct", "COV_KD_pct",
      "Mu5_over_MuCSR_CSR", "Mu5_over_MuCSR_KD", "beta_CSR", "beta_KD"], ra)
# ---- Table B.1: tail verification
keys = ["KDE_2k_silverman", "KDE_2k_x0.5", "KDE_2k_x1.5", "KDE_2k_scott", "weibull_min_2k", "gumbel_l_2k", f"KDE_{TV[0]['nbig']//1000}k_silverman"]
rb = []
for r in TV:
    kh = J["kde_h"][r["mode"]][lab(r["Lc"]) if fl(r["Lc"]) == INF else str(float(r["Lc"]))]
    rb.append([r["mode"], lab(r["Lc"]), f"{kh['h']:.3f}", f"{kh['h']/kh['sd']:.2f}",
               f"{100*r['results']['KDE_2k_silverman']['p_star']:.3f}"] + [f"{r['results'][k]['beta_is']:.2f}" for k in keys])
write("TableB1_tail_verification.csv", ["mode", "Lc_m", "h_GNm", "h_over_s", "p_star_pct"] + ["beta_" + k for k in keys], rb)
# ---- key in-text numbers
kn = []
for md in ("sag", "hog"):
    x = J["Lc_star"][md]; kn.append([f"Lc_star_{md}_m", f"{x['Lc_star_m']:.1f}"]); kn.append([f"Lc_star_over_halfB_{md}", f"{x['Lc_star_over_halfB']:.2f}"])
for L, a in J["age_below_target"]["sag"].items(): kn.append([f"age_beta_below_3.09_sag_Lc{L}", a])
write("key_numbers.csv", ["quantity", "value"], kn)
json.dump(J["map"], open(OUT / "Fig9_map_data.json", "w"), indent=1); print("Fig9_map_data.json")
