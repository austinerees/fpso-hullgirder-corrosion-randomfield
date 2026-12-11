"""Robustness of the relative results to the validation bias: repeat key cases with the CSR plate
effective-width factor reduced (HGRF_PLATE_KD=0.75 makes the solver reproduce the MST-3 test within 1 %).
usage: HGRF_PLATE_KD=0.75 NUMBA_CACHE_DIR=/tmp/nb_kd python robustness_kd.py"""
import json, os, sys
import numpy as np
sys.path.insert(0, ".")
from hgrf import fpso, smith, rf, benchmarks, reliability as rl
kd = float(os.environ.get("HGRF_PLATE_KD", "1.0"))
sec = fpso.build(); y, z, tc, tp = sec["y"], sec["z"], sec["tc"], sec["tp"]
loads = fpso.rule_loads()
out = dict(kd=kd, mst3=float(smith.ultimate(benchmarks.mst3(), mode="sag")[0][0]), cases=[])
m = tc * (25 - 7.5) / 17.5
for mode in ("sag", "hog"):
    Mi = smith.ultimate(sec, mode=mode)[0][0]; Mc = smith.ultimate(sec, 0.5 * tc[None, :], mode=mode)[0][0]
    Mun = smith.ultimate(sec, m[None, :], mode=mode)[0][0]
    for Lc in (0.0, 2.0, 10.0, np.inf):
        d, _ = rf.hierarchical_wastage(m, y, z, Lc, 2000, 777 + int(min(Lc, 99)), 0.3, 0.4, tp)
        Mu = smith.ultimate(sec, d, mode=mode)[0]
        V = rl.variables(rl.KDEDist(Mu), loads["Msw_" + mode], loads["Mw_" + mode], 0.5)
        b, u, a, x = rl.form(V); pf, cv, bis = rl.is_mc(V, u, n=200000, seed=5)
        out["cases"].append(dict(mode=mode, Lc=Lc, intact=float(Mi), csr=float(Mc), uniform=float(Mun),
                                 mean=float(Mu.mean()), cov=float(Mu.std() / Mu.mean()),
                                 p05_csr=float(np.percentile(Mu, 5) / Mc), beta_is=float(bis)))
json.dump(out, open(f"results/robust_kd{kd:.2f}.json", "w"), indent=1, default=float)
for c in out["cases"]:
    print(c["mode"], c["Lc"], round(c["mean"] / c["uniform"], 4), round(100 * c["cov"], 1), round(c["p05_csr"], 3), round(c["beta_is"], 2))
