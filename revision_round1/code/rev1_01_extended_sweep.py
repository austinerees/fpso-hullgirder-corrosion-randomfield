"""R1-8: extend the correlation-length sweep with Lc = 15, 20, 50, 100 m.
Uses the unmodified hgrf solver and run_all.run_block (same seed rule seed_of(tag,basis,level,Lc),
same delta_G/delta_S, KL energy 0.95, cap 0.6, N = 2000 LHS) and then the same reliability
procedure as run_all.py (KDE capacity, FORM + 2e5 importance samples, 20-bootstrap CI at 25 y, GoG)."""
import json, os, time, numpy as np
from rev1_common import RA, rl, RES
from scipy import stats
LC_NEW = [15.0, 20.0, 50.0, 100.0]
t0 = time.time()
rows, store = [], {}
for tag, dG, dS, only in (("base", RA.CFG["delta_G"], RA.CFG["delta_S"], None),
                          ("pureSpatial", 0.0, 0.5, ("A", "age"))):
    fj, fn = f"{RES}/block_{tag}_LcExt.json", f"{RES}/block_{tag}_LcExt.npz"
    if os.path.exists(fj) and os.path.exists(fn):
        r = json.load(open(fj)); z_ = np.load(fn); s = {k.replace("__", "|"): z_[k] for k in z_.files}
    else:
        r, s = RA.run_block(tag, dG, dS, "exp", LC_NEW, only)
        json.dump(r, open(fj, "w"), default=float)
        np.savez_compressed(fn, **{k.replace("|", "__"): v for k, v in s.items()})
    rows += r; store.update(s)
    print(tag, len(r), f"{time.time()-t0:.0f}s", flush=True)
loads = RA.loads
rel = []
for r_ in rows:
    if r_["basis"] != "age":
        continue
    Mu = store[f"{r_['block']}|age|{r_['level']}|{r_['mode']}|{r_['Lc']}"].astype(float)
    best, fits = rl.fit_mu(Mu)
    kde = rl.KDEDist(Mu)
    fes = RA.CFG["F_ENV"] if (r_["block"] == "base" and float(r_["level"]) == 25.0) else [1.0, 0.5]
    for fe in fes:
        V = rl.variables(kde, loads["Msw_" + r_["mode"]], loads["Mw_" + r_["mode"]], fe, RA.CFG["Tz"])
        b, u, a, x = rl.form(V)
        pf, cv, bis = rl.is_mc(V, u, n=200000, seed=5)
        ci = None
        if r_["block"] == "base" and float(r_["level"]) == 25.0 and fe == 0.5:
            rng = np.random.default_rng(99); bb = []
            for _ in range(20):
                Vb = rl.variables(rl.KDEDist(rng.choice(Mu, len(Mu))), loads["Msw_" + r_["mode"]],
                                  loads["Mw_" + r_["mode"]], fe, RA.CFG["Tz"])
                bb.append(rl.is_mc(Vb, u, n=50000, seed=6)[2])
            ci = [float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))]
        rel.append(dict(block=r_["block"], age=r_["level"], mode=r_["mode"], Lc=r_["Lc"], f_env=fe,
                        fit=best, beta_form=b, beta_is=bis, is_cov=cv, beta_ci=ci, kde_h=kde.h,
                        alpha=dict(zip([v[0] for v in V], np.round(a, 3).tolist()))))
    print("rel", r_["block"], r_["level"], r_["mode"], r_["Lc"], f"{time.time()-t0:.0f}s", flush=True)
json.dump(dict(LC_NEW=LC_NEW, rows=rows, rel=rel), open(f"{RES}/summary_LcExt.json", "w"), indent=1, default=float)
print("done", f"{time.time()-t0:.0f}s")
