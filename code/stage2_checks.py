"""Stage 2: verification & validation checks. Writes results/stage2_*.json/.npz"""
import json, sys, time
import numpy as np
sys.path.insert(0, ".")
from hgrf import fpso, smith, rf, benchmarks

out = {}
# ---- (a) validation: Nishihara MST-3 ------------------------------------------------
mst = benchmarks.mst3()
k, m, Mu, Ku = smith.curve(mst, mode="sag", nstep=160, dk=0.02)
out["mst3"] = dict(Mu_smith=float(Mu), Mu_test=5.88e8, Mu_FE_Shi2023=5.74e8,
                   err_test=float(Mu / 5.88e8 - 1), err_FE=float(Mu / 5.74e8 - 1))
np.savez("results/stage2_mst3_curve.npz", k=k, m=m)

# ---- (b) analytical verification on FPSO section -----------------------------------
sec = fpso.build()
N = len(sec["z"])
ep = {kk: (v.copy() if isinstance(v, np.ndarray) else v) for kk, v in sec.items()}
ep["kind"] = np.full(N, 2, dtype=np.int64)                 # all elasto-plastic
A = sec["b"] * sec["tp"] + sec["hw"] * sec["tw"] + sec["bf"] * sec["tf"]
F = A * sec["sy"]
order = np.argsort(sec["z"]); cF = np.cumsum(F[order])
zp = sec["z"][order][np.searchsorted(cF, cF[-1] / 2)]      # plastic NA (lumped)
# exact lumped plastic moment by bisection on NA
from scipy.optimize import brentq
fz = lambda zz: (F * np.sign(sec["z"] - zz)).sum()
zp = brentq(fz, sec["z"].min() + 1, sec["z"].max() - 1)
Mp = (F * np.abs(sec["z"] - zp)).sum()
Mu_ep, _ = smith.ultimate(ep, mode="sag", nstep=400, dk=0.05)
zna = (A * sec["z"]).sum() / A.sum(); I = (A * (sec["z"] - zna) ** 2).sum()
kk, mm, _, _ = smith.curve(ep, mode="sag", nstep=10, dk=0.01)
out["verify"] = dict(Mp_analytic=Mp, Mu_EP_smith=float(Mu_ep[0]), err_Mp=float(Mu_ep[0] / Mp - 1),
                     EIk_ratio_small_curv=float(mm[0] / (sec["E"][0] * I * kk[0])))
# ---- (c) intact / zero wastage / Lc->inf sanity ------------------------------------
res = {}
for mode in ("sag", "hog"):
    M0 = smith.ultimate(sec, mode=mode)[0][0]
    Z, kmod, en = rf.gaussian_field(sec["y"], sec["z"], 0.5, 50, seed=11)
    d0, _ = rf.wastage(0.0 * sec["tc"], Z, 0.5, sec["tp"])
    Mz = smith.ultimate(sec, d0, mode=mode)[0]
    m = 1.0 * sec["tc"]
    Zi, _, _ = rf.gaussian_field(sec["y"], sec["z"], np.inf, 20, seed=12)
    di, _ = rf.wastage(m, Zi, 0.5, sec["tp"])
    Mi = smith.ultimate(sec, di, mode=mode)[0]
    X = di[:, 0] / m[0]
    Mu_uni = np.array([smith.ultimate(sec, (m * x)[None, :], mode=mode)[0][0] for x in X])
    Zd, _, _ = rf.gaussian_field(sec["y"], sec["z"], np.inf, 5, seed=13)
    dd, _ = rf.wastage(m, Zd, 0.0, sec["tp"])
    Mdet = smith.ultimate(sec, dd, mode=mode)[0]
    Muni = smith.ultimate(sec, m[None, :], mode=mode)[0][0]
    res[mode] = dict(Mu_intact=M0, zero_wastage_maxrelerr=float(np.max(np.abs(Mz / M0 - 1))),
                     Lcinf_vs_uniform_maxrelerr=float(np.max(np.abs(Mi / Mu_uni - 1))),
                     Lcinf_delta0_vs_uniform_relerr=float(np.max(np.abs(Mdet / Muni - 1))),
                     Mu_CSR_net=float(smith.ultimate(sec, 0.5 * sec["tc"][None, :], mode=mode)[0][0]))
out["sanity"] = res
# ---- (d) discretisation & curvature-step sensitivity -------------------------------
disc = []
for ns, nb in ((1, 2), (2, 4), (4, 4), (8, 8), (16, 16)):
    s2 = fpso.build(nstrip=ns, nbilge=nb)
    disc.append(dict(nstrip=ns, nbilge=nb, N=len(s2["z"]),
                     sag=float(smith.ultimate(s2, mode="sag")[0][0]),
                     hog=float(smith.ultimate(s2, mode="hog")[0][0])))
out["discretisation"] = disc
stp = []
for dk in (0.2, 0.1, 0.05, 0.025, 0.0125):
    stp.append(dict(dk=dk, sag=float(smith.ultimate(sec, mode="sag", dk=dk, nstep=int(4 / dk))[0][0]),
                    hog=float(smith.ultimate(sec, mode="hog", dk=dk, nstep=int(4 / dk))[0][0])))
out["curv_step"] = stp
# ---- (e) KL truncation energy -------------------------------------------------------
kl = []
for Lc in (0.5, 1, 2, 5, 10):
    for ker in ("exp", "sqexp"):
        _, kmod, en = rf.kl_basis(sec["y"], sec["z"], Lc, ker, 0.95)
        kl.append(dict(Lc=Lc, kernel=ker, modes=kmod, energy=en))
out["kl"] = kl
# ---- (f) Monte Carlo convergence ----------------------------------------------------
mc = {}
for mode in ("sag", "hog"):
    for Lc in (2.0, np.inf):
        Z, _, _ = rf.gaussian_field(sec["y"], sec["z"], Lc, 6000, seed=2026)
        d, cap = rf.wastage(1.0 * sec["tc"], Z, 0.5, sec["tp"])
        Mu = smith.ultimate(sec, d, mode=mode)[0]
        mc[f"{mode}_Lc{Lc}"] = Mu
np.savez("results/stage2_mc_convergence.npz", **mc)
out["mc_conv"] = {kk: dict(n=len(v), mean_2000=float(v[:2000].mean()), mean_6000=float(v.mean()),
                           cov_2000=float(v[:2000].std() / v[:2000].mean()),
                           cov_6000=float(v.std() / v.mean())) for kk, v in mc.items()}
json.dump(out, open("results/stage2_checks.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
