"""Production Monte Carlo study.  Reproduces every result used in the paper.
Usage: python run_all.py   (then: python make_figures.py)
Seeds fixed; outputs in results/."""
import json, sys, time
import numpy as np
sys.path.insert(0, ".")
from hgrf import fpso, smith, rf, reliability as rl

CFG = dict(
    LC=[0.0, 0.5, 1.0, 2.0, 5.0, 10.0, np.inf], N=2000, delta_G=0.3, delta_S=0.4,
    kernel="exp", energy=0.95, cap=0.6,
    SETA=[0.1, 0.2, 0.3, 0.5],            # mean wastage as fraction of CSR tc
    SETB=[0.10, 0.20, 0.30],              # mean wastage as fraction of gross thickness
    AGES=[10, 15, 20, 25, 30], Tc=7.5, Tref=25.0,   # linear model: m = tc (T-Tc)/(Tref-Tc)
    F_ENV=[1.0, 0.6, 0.5, 0.4], Tz=8.0, BETA_T=3.09)
sec = fpso.build()
y, z, tc, tp = sec["y"], sec["z"], sec["tc"], sec["tp"]
loads = fpso.rule_loads()


def seed_of(*a):
    return abs(hash(tuple(str(x) for x in a))) % (2 ** 31) if False else int(
        sum((i + 1) * ord(c) for i, c in enumerate("|".join(map(str, a)))) % 2_147_483_647)


def cases():
    for f in CFG["SETA"]:
        yield ("A", f, f * tc)
    for p in CFG["SETB"]:
        yield ("B", p, p * tp)
    for T in CFG["AGES"]:
        yield ("age", T, tc * max(0.0, T - CFG["Tc"]) / (CFG["Tref"] - CFG["Tc"]))


def run_block(tag, dG, dS, kernel="exp", LCs=None, only=None):
    rows, store = [], {}
    LCs = CFG["LC"] if LCs is None else LCs
    for (basis, lev, m) in cases():
        if only and basis not in only:
            continue
        for mode in ("sag", "hog"):
            Muni = smith.ultimate(sec, m[None, :], mode=mode)[0][0]
            for Lc in LCs:
                sd = seed_of(tag, basis, lev, Lc)          # same field for sag & hog
                d, info = rf.hierarchical_wastage(m, y, z, Lc, CFG["N"], sd, dG, dS, tp,
                                                  kernel, CFG["energy"], CFG["cap"])
                Mu = smith.ultimate(sec, d, mode=mode)[0]
                key = f"{tag}|{basis}|{lev}|{mode}|{Lc}"
                store[key] = Mu.astype(np.float32)
                rows.append(dict(block=tag, basis=basis, level=lev, mode=mode, Lc=Lc,
                                 mean=float(Mu.mean()), cov=float(Mu.std() / Mu.mean()),
                                 p05=float(np.percentile(Mu, 5)), Mu_uniform_mean=float(Muni),
                                 modes=info["modes"], energy=info["energy"], capped=info["capped"]))
    return rows, store


if __name__ == "__main__":
    t0 = time.time()
    out_rows, out_store = [], {}
    blocks = [("base", CFG["delta_G"], CFG["delta_S"], "exp", None, None),
              ("pureSpatial", 0.0, 0.5, "exp", None, ("A", "age")),
              ("dS0.2", CFG["delta_G"], 0.2, "exp", [0.0, 1.0, 2.0, 5.0, np.inf], ("age",)),
              ("dS0.6", CFG["delta_G"], 0.6, "exp", [0.0, 1.0, 2.0, 5.0, np.inf], ("age",)),
              ("sqexp", CFG["delta_G"], CFG["delta_S"], "sqexp", [0.5, 1.0, 2.0, 5.0, 10.0], ("age",))]
    import os
    for tag, dG, dS, ker, LCs, only in blocks:
        fj, fn = f"results/block_{tag}.json", f"results/block_{tag}.npz"
        if os.path.exists(fj) and os.path.exists(fn):          # resumable
            r = json.load(open(fj)); z_ = np.load(fn)
            s = {k.replace("__", "|"): z_[k] for k in z_.files}
        else:
            r, s = run_block(tag, dG, dS, ker, LCs, only)
            json.dump(r, open(fj, "w"), default=float)
            np.savez_compressed(fn, **{k.replace("|", "__"): v for k, v in s.items()})
        out_rows += r; out_store.update(s)
        print(tag, len(r), f"{time.time()-t0:.0f}s", flush=True)
    intact = {m: float(smith.ultimate(sec, mode=m)[0][0]) for m in ("sag", "hog")}
    csr = {m: float(smith.ultimate(sec, 0.5 * tc[None, :], mode=m)[0][0]) for m in ("sag", "hog")}
    # ---------------- reliability -------------------------------------------------
    rel = []
    for r_ in out_rows:
        if r_["block"] not in ("base", "pureSpatial", "dS0.2", "dS0.6") or r_["basis"] != "age":
            continue
        Mu = out_store[f"{r_['block']}|age|{r_['level']}|{r_['mode']}|{r_['Lc']}"].astype(float)
        best, fits = rl.fit_mu(Mu)            # parametric fit reported for information only
        kde = rl.KDEDist(Mu)
        fes = CFG["F_ENV"] if (r_["block"] == "base" and float(r_["level"]) == 25.0) else [1.0, 0.5]
        for fe in fes:
            V = rl.variables(kde, loads["Msw_" + r_["mode"]], loads["Mw_" + r_["mode"]], fe, CFG["Tz"])
            b, u, a, x = rl.form(V)
            pf, cv, bis = rl.is_mc(V, u, n=200000, seed=5)
            ci = None
            if r_["block"] == "base" and float(r_["level"]) == 25.0 and fe == 0.5:
                rng = np.random.default_rng(99); bb = []
                for _ in range(20):        # bootstrap of the 2000 capacity samples (tail uncertainty)
                    Vb = rl.variables(rl.KDEDist(rng.choice(Mu, len(Mu))), loads["Msw_" + r_["mode"]],
                                      loads["Mw_" + r_["mode"]], fe, CFG["Tz"])
                    bb.append(rl.is_mc(Vb, u, n=50000, seed=6)[2])
                ci = [float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))]
            rel.append(dict(block=r_["block"], age=r_["level"], mode=r_["mode"], Lc=r_["Lc"], f_env=fe,
                            fit=best, beta_form=b, beta_is=bis, is_cov=cv, beta_ci=ci,
                            alpha=dict(zip([v[0] for v in V], np.round(a, 3).tolist()))))
        print("rel", r_["block"], r_["level"], r_["mode"], r_["Lc"], f"{time.time()-t0:.0f}s", flush=True)
    # deterministic reference reliabilities (intact / CSR net / uniform mean, with Mu model unc. only)
    from scipy import stats
    ref = []
    for mode in ("sag", "hog"):
        for lab, M in (("intact", intact[mode]), ("csr_net", csr[mode])):
            for fe in CFG["F_ENV"]:
                V = rl.variables(stats.norm(M, 1e-6 * M), loads["Msw_" + mode], loads["Mw_" + mode], fe, CFG["Tz"])
                ref.append(dict(case=lab, mode=mode, f_env=fe, beta=rl.form(V)[0]))
    np.savez_compressed("results/mc_samples.npz", **{k.replace("|", "__"): v for k, v in out_store.items()})
    json.dump(dict(cfg={k: (v if not isinstance(v, list) else [str(x) for x in v]) for k, v in CFG.items()},
                   intact=intact, csr_net=csr, loads=loads, rows=out_rows, rel=rel, ref=ref),
              open("results/summary.json", "w"), indent=1, default=float)
    print("done", f"{time.time()-t0:.0f}s")
