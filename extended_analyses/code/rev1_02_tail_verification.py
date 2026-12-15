"""R1-10: KDE bandwidth disclosure and tail-extrapolation verification (25 years, GoG f_env = 0.5).
For Lc in {0, 2, 10, 20, 50, inf} and both modes:
  (i)  baseline: 2 000 production samples, Gaussian KDE with Silverman rule h = 0.9 min(s, IQR/1.34) n^-1/5
  (ii) same samples, bandwidth x0.5 and x1.5, and Scott rule h = 1.06 s n^-1/5
  (iii) parametric lower-tail models fitted to the 2 000 samples: weibull_min and gumbel_l (and the AIC choice)
  (iv) N = 50 000 NEW Latin-hypercube realisations (independent seed), Gaussian KDE (Silverman) and empirical tail
Reliability for every capacity model: identical limit state, FORM + importance sampling (2e5, seed 5).
Also reported: capacity fractile at the FORM design point, p* = Phi(u*_Mu), i.e. how deep in the
capacity tail the failure probability is actually governed."""
import json, os, time, numpy as np
from scipy import stats
from rev1_common import RA, rl, rf, smith, RES, CODE
t0 = time.time()
NBIG = int(os.environ.get("REV1_NBIG", 50000))
LCS = [0.0, 2.0, 10.0, 20.0, 50.0, np.inf]
base = np.load(os.path.join(CODE, "results", "block_base.npz"))
ext = np.load(os.path.join(RES, "block_base_LcExt.npz"))
mm = [c[2] for c in RA.cases() if c[0] == "age" and float(c[1]) == 25.0][0]
loads, fe, Tz = RA.loads, 0.5, RA.CFG["Tz"]


class Scaled(rl.KDEDist):
    def __init__(self, x, factor=1.0, rule="silverman", ngrid=4000):
        x = np.asarray(x, float); n, sd = len(x), x.std(ddof=1)
        iqr = np.subtract(*np.percentile(x, [75, 25]))
        h0 = 0.9 * min(sd, iqr / 1.34) * n ** (-0.2) if rule == "silverman" else 1.06 * sd * n ** (-0.2)
        self.h = factor * h0; self.x = x
        lo, hi = x.min() - 8 * self.h, x.max() + 8 * self.h
        self.g = np.linspace(lo, hi, ngrid)
        # vectorised in chunks (identical result to the list comprehension of KDEDist)
        F = np.empty(ngrid)
        for i in range(0, ngrid, 200):
            F[i:i+200] = stats.norm.cdf((self.g[i:i+200, None] - x[None, :]) / self.h).mean(1)
        self.F = np.maximum.accumulate(F)
        self.mean_, self.std_ = x.mean(), np.sqrt(sd ** 2 + self.h ** 2)
        from scipy.interpolate import PchipInterpolator
        uu = stats.norm.ppf(np.clip(self.F, 1e-300, 1 - 1e-16))
        ok = np.isfinite(uu) & (np.diff(np.concatenate([[-np.inf], uu])) > 1e-12)
        self._inv = PchipInterpolator(uu[ok], self.g[ok], extrapolate=True)
        self._fwd = PchipInterpolator(self.g[ok], uu[ok], extrapolate=True)


def beta_of(dist, mode):
    V = rl.variables(dist, loads["Msw_" + mode], loads["Mw_" + mode], fe, Tz)
    b, u, a, x = rl.form(V)
    pf, cv, bis = rl.is_mc(V, u, n=200000, seed=5)
    return dict(beta_form=float(b), beta_is=float(bis), is_cov=float(cv), pf=float(pf),
                u_Mu=float(u[2]), p_star=float(stats.norm.cdf(u[2])), Mu_star=float(x[2]),
                alpha_Mu2=float(a[2] ** 2))


out = []
for mode in ("sag", "hog"):
    for Lc in LCS:
        key = f"base__age__25__{mode}__{Lc}"
        x2k = (base[key] if key in base.files else ext[key]).astype(float)
        rec = dict(mode=mode, Lc=Lc, n=len(x2k))
        n, sd = len(x2k), x2k.std(ddof=1); iqr = np.subtract(*np.percentile(x2k, [75, 25]))
        rec["h_silverman"] = float(0.9 * min(sd, iqr / 1.34) * n ** -0.2)
        rec["h_scott"] = float(1.06 * sd * n ** -0.2)
        rec["sd"], rec["iqr134"], rec["mean"] = float(sd), float(iqr / 1.34), float(x2k.mean())
        rec["h_over_sd"] = rec["h_silverman"] / rec["sd"]
        rec["min_2k"] = float(x2k.min())
        res = {}
        res["KDE_2k_silverman"] = beta_of(rl.KDEDist(x2k), mode)          # production model (identical code)
        res["KDE_2k_x0.5"] = beta_of(Scaled(x2k, 0.5), mode)
        res["KDE_2k_x1.5"] = beta_of(Scaled(x2k, 1.5), mode)
        res["KDE_2k_scott"] = beta_of(Scaled(x2k, 1.0, "scott"), mode)
        best, fits = rl.fit_mu(x2k)
        rec["aic_best_2k"] = best
        rec["aic_2k"] = {k: float(v["aic"]) for k, v in fits.items()}
        for fam in ("weibull_min", "gumbel_l"):
            if fam in fits:
                res[f"{fam}_2k"] = beta_of(fits[fam]["dist"], mode)
        # independent large sample
        sd_seed = RA.seed_of("tailN%d" % NBIG, "age", 25, Lc)
        fn = f"{RES}/tail_N{NBIG}_{mode}_{Lc}.npy"
        if os.path.exists(fn):
            xb = np.load(fn)
        else:
            d, info = rf.hierarchical_wastage(mm, RA.y, RA.z, Lc, NBIG, sd_seed, RA.CFG["delta_G"],
                                              RA.CFG["delta_S"], RA.tp, "exp", RA.CFG["energy"], RA.CFG["cap"])
            xb = smith.ultimate(RA.sec, d, mode=mode)[0]; del d
            np.save(fn, xb.astype(np.float32))
        xb = np.asarray(xb, float)
        rec["nbig"] = NBIG; rec["mean_big"] = float(xb.mean()); rec["cov_big"] = float(xb.std() / xb.mean())
        rec["cov_2k"] = float(sd / x2k.mean())
        res[f"KDE_{NBIG//1000}k_silverman"] = beta_of(Scaled(xb, 1.0), mode)
        bestb, fitsb = rl.fit_mu(xb); rec["aic_best_big"] = bestb
        # fractile comparison: KDE(2k) vs empirical(big) at deep fractiles
        k2 = rl.KDEDist(x2k)
        fr = {}
        for p in (0.05, 0.01, 1e-3, 1e-4):
            fr[str(p)] = dict(kde2k=float(k2.ppf(p)), emp2k=float(np.quantile(x2k, p)) if p * n >= 1 else None,
                              empbig=float(np.quantile(xb, p)) if p * NBIG >= 1 else None)
        rec["fractiles"] = fr
        rec["results"] = res
        out.append(rec)
        json.dump(out, open(f"{RES}/tail_verification.json", "w"), indent=1, default=float)
        print(mode, Lc, {k: round(v["beta_is"], 3) for k, v in res.items()}, "p*=%.2e" % res["KDE_2k_silverman"]["p_star"],
              f"{time.time()-t0:.0f}s", flush=True)
print("done")
