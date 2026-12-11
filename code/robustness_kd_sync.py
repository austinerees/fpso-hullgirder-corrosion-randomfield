"""Robustness of the relative results to the validation bias (Table A.3), synchronised with the main study:
the wastage fields use exactly the same Latin-hypercube seeds as the base 25-year cases of run_all.py
(seed_of('base', 'age', 25, Lc)), and the capacity enters the reliability analysis through the same Gaussian
kernel density (KDE), FORM design point and importance sampling (2e5 samples, seed 5).  With
HGRF_PLATE_KD = 1.0 the CSR column therefore reproduces Table 5 exactly.
usage (PowerShell):  $env:HGRF_PLATE_KD='0.75'; $env:NUMBA_CACHE_DIR="$env:TEMP\\nb_kd075"; python robustness_kd_sync.py
"""
import json, os, sys
import numpy as np
sys.path.insert(0, ".")
from hgrf import fpso, smith, rf, benchmarks, reliability as rl
from run_all import seed_of, CFG

kd = float(os.environ.get("HGRF_PLATE_KD", "1.0"))
sec = fpso.build(); y, z, tc, tp = sec["y"], sec["z"], sec["tc"], sec["tp"]
loads = fpso.rule_loads()
out = dict(kd=kd, seeds="run_all.seed_of('base','age',25,Lc)", mst3=float(smith.ultimate(benchmarks.mst3(), mode="sag")[0][0]), cases=[])
T = 25
m = tc * max(0.0, T - CFG["Tc"]) / (CFG["Tref"] - CFG["Tc"])
for mode in ("sag", "hog"):
    Mi = smith.ultimate(sec, mode=mode)[0][0]; Mc = smith.ultimate(sec, 0.5 * tc[None, :], mode=mode)[0][0]
    Mun = smith.ultimate(sec, m[None, :], mode=mode)[0][0]
    for Lc in (0.0, 2.0, 10.0, np.inf):
        sd = seed_of("base", "age", T, Lc)
        d, _ = rf.hierarchical_wastage(m, y, z, Lc, CFG["N"], sd, CFG["delta_G"], CFG["delta_S"], tp,
                                       CFG["kernel"], CFG["energy"], CFG["cap"])
        Mu = smith.ultimate(sec, d, mode=mode)[0]
        V = rl.variables(rl.KDEDist(Mu), loads["Msw_" + mode], loads["Mw_" + mode], 0.5, CFG["Tz"])
        b, u, a, x = rl.form(V); pf, cv, bis = rl.is_mc(V, u, n=200000, seed=5)
        out["cases"].append(dict(mode=mode, Lc=Lc, seed=sd, intact=float(Mi), csr=float(Mc), uniform=float(Mun),
                                 mean=float(Mu.mean()), cov=float(Mu.std() / Mu.mean()),
                                 p05_csr=float(np.percentile(Mu, 5) / Mc), beta_is=float(bis), beta_form=float(b)))
        c = out["cases"][-1]
        print(mode, Lc, sd, round(c["mean"] / 1e12, 4), round(100 * c["cov"], 2), round(c["p05_csr"], 3), round(c["beta_is"], 3), flush=True)
json.dump(out, open(f"results/robust_kd{kd:.2f}_sync.json", "w"), indent=1, default=float)
