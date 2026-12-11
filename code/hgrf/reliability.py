"""Annual hull-girder reliability: g = Xu*Xys*Mu - (Xsw*Msw + Xw*Mw).

Stochastic model after Parunov et al. (2024), J. Mar. Sci. Eng. 12:642 (SWBM normal,
70 % of permissible, COV 0.20; model uncertainties normal), with the annual extreme
VWBM taken as Gumbel derived from an exponential (Weibull h=1) long-term
distribution anchored at the rule value (exceedance 1e-8 per cycle).
FORM (HL-RF, Rosenblatt for independent marginals) + importance-sampling MC check.
"""
import numpy as np
from scipy import stats, optimize


def gumbel_annual(M_rule, f_env=1.0, Tz=8.0, p_rule=1e-8):
    n = 365.25 * 24 * 3600 / Tz
    q = f_env * M_rule / np.log(1.0 / p_rule)
    loc = q * np.log(n)
    return stats.gumbel_r(loc=loc, scale=q)


def fit_mu(samples):
    """Fit candidate distributions to Mu samples; return best by AIC and table."""
    out = {}
    x = np.asarray(samples)
    for name, dist in (("normal", stats.norm), ("lognormal", stats.lognorm),
                       ("weibull_min", stats.weibull_min), ("gumbel_l", stats.gumbel_l)):
        try:
            if name == "lognormal":
                p = dist.fit(x, floc=0)
            elif name == "weibull_min":
                p = dist.fit(x, floc=0)
            else:
                p = dist.fit(x)
            ll = dist.logpdf(x, *p).sum()
            k = len(p) - (1 if name in ("lognormal", "weibull_min") else 0)
            ks = stats.kstest(x, dist.cdf, args=p).pvalue
            out[name] = dict(params=p, aic=2 * k - 2 * ll, ks_p=ks, dist=dist(*p))
        except Exception:
            pass
    best = min(out, key=lambda k: out[k]["aic"])
    return best, out


def variables(Mu_dist, Msw_perm, Mw_rule, f_env=1.0, Tz=8.0):
    V = [
        ("Xu", stats.norm(1.0, 0.10)),
        ("Xys", stats.lognorm(s=np.sqrt(np.log1p(0.06 ** 2)),
                              scale=1.10 / np.sqrt(1 + 0.06 ** 2))),
        ("Mu", Mu_dist),
        ("Xsw", stats.norm(1.0, 0.10)),
        ("Msw", stats.norm(0.7 * Msw_perm, 0.2 * 0.7 * Msw_perm)),
        ("Xw", stats.norm(1.0, 0.10)),
        ("Xnl", stats.norm(1.0, 0.10)),
        ("Mw", gumbel_annual(Mw_rule, f_env, Tz)),
    ]
    return V


def g(x):
    Xu, Xys, Mu, Xsw, Msw, Xw, Xnl, Mw = x.T if x.ndim == 2 else x
    return Xu * Xys * Mu - (Xsw * Msw + Xw * Xnl * Mw)


def form(V, tol=1e-6, itmax=200):
    dists = [d for _, d in V]
    n = len(dists)

    def x_of_u(u):
        return np.array([d.ppf(stats.norm.cdf(ui)) for d, ui in zip(dists, u)])

    u = np.zeros(n)
    beta = 0.0
    for it in range(itmax):
        x = x_of_u(u)
        gx = g(x)
        grad = np.zeros(n)
        for i in range(n):
            h = 1e-3
            up = u.copy(); up[i] += h
            um = u.copy(); um[i] -= h
            grad[i] = (g(x_of_u(up)) - g(x_of_u(um))) / (2 * h)
        un = (grad @ u - gx) / (grad @ grad) * grad
        step = un - u
        # iHL-RF: damp the step if the merit function does not decrease
        merit = lambda v: 0.5 * v @ v + 10.0 * abs(g(x_of_u(v))) / max(abs(g(x_of_u(np.zeros(n)))), 1e-30) * 10
        lam = 1.0
        m0 = merit(u)
        while lam > 1e-3 and merit(u + lam * step) > m0 and it > 0:
            lam *= 0.5
        u_new = u + lam * step
        if np.linalg.norm(u_new - u) < tol * max(1.0, np.linalg.norm(u)):
            u = u_new
            break
        u = u_new
    # refine with SLSQP: min |u|^2 subject to g(u) = 0 (robust against HL-RF oscillation)
    g0 = abs(g(x_of_u(np.zeros(n))))
    best_u = u
    for start in (u, 0.5 * u, -np.ones(n) * 0.1):
        res = optimize.minimize(lambda v: v @ v, start, jac=lambda v: 2 * v, method="SLSQP",
                                constraints=[dict(type="eq", fun=lambda v: g(x_of_u(v)) / g0)],
                                options=dict(ftol=1e-10, maxiter=300))
        if res.success and abs(g(x_of_u(res.x))) / g0 < 1e-6 and res.x @ res.x < best_u @ best_u + 1e-9 \
                or (abs(g(x_of_u(best_u))) / g0 > 1e-4 and res.success):
            best_u = res.x
    u = best_u
    beta = float(np.linalg.norm(u) * np.sign(g(x_of_u(np.zeros(n)))))
    alpha = -u / np.linalg.norm(u)
    return beta, u, alpha, x_of_u(u)


def is_mc(V, u_star, n=200_000, seed=1):
    """Importance sampling centred at the FORM design point (standard normal space)."""
    rng = np.random.default_rng(seed)
    dists = [d for _, d in V]
    U = rng.standard_normal((n, len(dists))) + u_star
    X = np.column_stack([d.ppf(stats.norm.cdf(U[:, i])) for i, d in enumerate(dists)])
    w = np.exp(-0.5 * (U ** 2).sum(1) + 0.5 * ((U - u_star) ** 2).sum(1))
    I = (g(X) <= 0).astype(float) * w
    pf = I.mean()
    cov = I.std() / (np.sqrt(n) * pf) if pf > 0 else np.inf
    return pf, cov, -stats.norm.ppf(pf) if pf > 0 else np.inf


class KDEDist:
    """Smoothed empirical distribution of Monte Carlo capacity samples (Gaussian kernel,
    Silverman bandwidth).  Used for M_u in FORM/IS so that no parametric family has to be
    selected (avoids artefacts from switching between fitted families)."""

    def __init__(self, x, ngrid=4000):
        x = np.asarray(x, float)
        n, sd = len(x), x.std(ddof=1)
        iqr = np.subtract(*np.percentile(x, [75, 25]))
        self.h = 0.9 * min(sd, iqr / 1.34) * n ** (-0.2)
        self.x = x
        lo, hi = x.min() - 8 * self.h, x.max() + 8 * self.h
        self.g = np.linspace(lo, hi, ngrid)
        self.F = np.array([stats.norm.cdf((gi - x) / self.h).mean() for gi in self.g])
        self.F = np.maximum.accumulate(self.F)
        self.mean_, self.std_ = x.mean(), np.sqrt(sd ** 2 + self.h ** 2)
        from scipy.interpolate import PchipInterpolator
        # smooth monotone inverse in the standard-normal space (C1, suited to FORM gradients)
        uu = stats.norm.ppf(np.clip(self.F, 1e-300, 1 - 1e-16))
        ok = np.isfinite(uu) & (np.diff(np.concatenate([[-np.inf], uu])) > 1e-12)
        self._inv = PchipInterpolator(uu[ok], self.g[ok], extrapolate=True)
        self._fwd = PchipInterpolator(self.g[ok], uu[ok], extrapolate=True)

    def cdf(self, v):
        return stats.norm.cdf(self._fwd(v))

    def ppf(self, p):
        return self._inv(stats.norm.ppf(p))

    def mean(self):
        return self.mean_

    def std(self):
        return self.std_
