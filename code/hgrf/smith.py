"""Smith incremental-iterative progressive-collapse solver (IACS CSR Pt1 Ch5 App2),
vectorised over Monte Carlo realisations with numba.

Section is a dict of 1-D numpy arrays (length N):
  kind, stype (int64); E, sy, b, tp, hw, tw, bf, tf, l, lp, s, z, y (float64)
For stiffener elements b == s (attached plating width).  Thickness reductions
d[R,N] (mm) are applied to tp, tw and tf of each element.
"""
import math
import numpy as np
from numba import njit, prange
from .les import les, sigma_ET

KEYS_F = ("E", "sy", "b", "tp", "hw", "tw", "bf", "tf", "l", "lp", "s", "z", "y")


@njit(cache=True)
def _force(zna, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp,
           sET, A):
    F = 0.0
    M = 0.0
    for i in range(z.shape[0]):
        e = sgn * kap * (z[i] - zna) * E[i] / sy[i]
        sig = les(e, kind[i], stype[i], E[i], sy[i], s[i], tp[i], hw[i], tw[i],
                  bf[i], tf[i], l[i], lp[i], sET[i])
        F += sig * A[i]
        M += sig * A[i] * (z[i] - zna)
    return F, sgn * M


@njit(cache=True)
def _solve_na(z0, kap, sgn, zlo, zhi, z, kind, stype, E, sy, s, b, tp, hw, tw, bf,
              tf, l, lp, sET, A):
    # bracket around previous NA, expand if necessary (F decreasing in zna for sgn=+1)
    d = 200.0
    a = max(zlo, z0 - d)
    c = min(zhi, z0 + d)
    Fa, _ = _force(a, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    Fc, _ = _force(c, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    it = 0
    while Fa * Fc > 0.0 and it < 40:
        d *= 2.0
        a = max(zlo, z0 - d)
        c = min(zhi, z0 + d)
        Fa, _ = _force(a, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
        Fc, _ = _force(c, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
        it += 1
    # Illinois regula falsi
    side = 0
    zm = 0.5 * (a + c)
    for k in range(80):
        zm = (a * Fc - c * Fa) / (Fc - Fa) if Fc != Fa else 0.5 * (a + c)
        Fm, _ = _force(zm, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
        if abs(c - a) < 0.05 or Fm == 0.0:
            break
        if Fm * Fc > 0.0:
            c = zm
            Fc = Fm
            if side == -1:
                Fa *= 0.5
            side = -1
        else:
            a = zm
            Fa = Fm
            if side == 1:
                Fc *= 0.5
            side = 1
    return zm


@njit(cache=True)
def _prep(d_row, kind, stype, E, sy, s, b, tp0, hw, tw0, bf, tf0, l, tmin_frac):
    n = kind.shape[0]
    tp = np.empty(n)
    tw = np.empty(n)
    tf = np.empty(n)
    A = np.empty(n)
    sET = np.empty(n)
    for i in range(n):
        tp[i] = max(tp0[i] - d_row[i], tmin_frac * tp0[i])
        tw[i] = max(tw0[i] - d_row[i], tmin_frac * tw0[i]) if tw0[i] > 0 else 0.0
        tf[i] = max(tf0[i] - d_row[i], tmin_frac * tf0[i]) if tf0[i] > 0 else 0.0
        A[i] = b[i] * tp[i] + hw[i] * tw[i] + bf[i] * tf[i]
        if kind[i] == 0:
            sET[i] = sigma_ET(E[i], s[i], tp[i], hw[i], tw[i], bf[i], tf[i], l[i], stype[i])
        else:
            sET[i] = 0.0
    return tp, tw, tf, A, sET


@njit(cache=True)
def _one(d_row, sgn, kapY, nstep, dk, kind, stype, E, sy, s, b, tp0, hw, tw0, bf,
         tf0, l, lp, z, tmin_frac, curve_k, curve_m):
    tp, tw, tf, A, sET = _prep(d_row, kind, stype, E, sy, s, b, tp0, hw, tw0, bf, tf0, l, tmin_frac)
    zlo = z.min()
    zhi = z.max()
    # elastic NA as start
    zna = (A * z).sum() / A.sum()
    Mmax = -1e30
    kmax = 0.0
    znamax = zna
    kprev = 0.0
    for k in range(1, nstep + 1):
        kap = k * dk * kapY
        zna = _solve_na(zna, kap, sgn, zlo, zhi, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
        _, M = _force(zna, kap, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
        if curve_k.shape[0] > 0:
            curve_k[k - 1] = kap
            curve_m[k - 1] = M
        if M > Mmax:
            Mmax = M
            kmax = kap
            znamax = zna
        elif M < 0.85 * Mmax and curve_k.shape[0] == 0:
            break
    # golden-section refinement around the discrete peak
    a = max(kmax - dk * kapY, 1e-12)
    c = kmax + dk * kapY
    g = 0.5 * (math.sqrt(5.0) - 1.0)
    x1 = c - g * (c - a)
    x2 = a + g * (c - a)
    z1 = _solve_na(znamax, x1, sgn, zlo, zhi, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    _, f1 = _force(z1, x1, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    z2 = _solve_na(znamax, x2, sgn, zlo, zhi, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    _, f2 = _force(z2, x2, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    for it in range(14):
        if f1 > f2:
            c = x2
            x2 = x1
            f2 = f1
            x1 = c - g * (c - a)
            z1 = _solve_na(znamax, x1, sgn, zlo, zhi, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
            _, f1 = _force(z1, x1, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
        else:
            a = x1
            x1 = x2
            f1 = f2
            x2 = a + g * (c - a)
            z2 = _solve_na(znamax, x2, sgn, zlo, zhi, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
            _, f2 = _force(z2, x2, sgn, z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    fbest = max(f1, f2, Mmax)
    kbest = x1 if f1 >= f2 else x2
    if Mmax >= fbest:
        kbest = kmax
    return fbest, kbest


@njit(parallel=True, cache=True)
def _batch(D, sgn, kapY, nstep, dk, kind, stype, E, sy, s, b, tp0, hw, tw0, bf, tf0,
           l, lp, z, tmin_frac):
    R = D.shape[0]
    Mu = np.empty(R)
    Ku = np.empty(R)
    empty = np.empty(0)
    for r in prange(R):
        Mu[r], Ku[r] = _one(D[r], sgn, kapY, nstep, dk, kind, stype, E, sy, s, b,
                            tp0, hw, tw0, bf, tf0, l, lp, z, tmin_frac, empty, empty)
    return Mu, Ku


def kappa_yield(sec):
    A = sec["b"] * sec["tp"] + sec["hw"] * sec["tw"] + sec["bf"] * sec["tf"]
    zna = (A * sec["z"]).sum() / A.sum()
    c = np.max(np.abs(sec["z"] - zna))
    sy = np.min(sec["sy"])
    return sy / (sec["E"][0] * c)


def _args(sec):
    return (sec["kind"].astype(np.int64), sec["stype"].astype(np.int64), sec["E"], sec["sy"],
            sec["s"], sec["b"], sec["tp"], sec["hw"], sec["tw"], sec["bf"], sec["tf"],
            sec["l"], sec["lp"], sec["z"])


def ultimate(sec, D=None, mode="sag", nstep=80, dk=0.05, tmin_frac=0.2):
    """Ultimate moment(s) [N mm] for thickness-reduction matrix D [R,N] (mm)."""
    N = sec["z"].shape[0]
    if D is None:
        D = np.zeros((1, N))
    D = np.ascontiguousarray(np.atleast_2d(D), dtype=np.float64)
    sgn = 1.0 if mode == "sag" else -1.0
    kY = kappa_yield(sec)
    return _batch(D, sgn, kY, nstep, dk, *_args(sec), tmin_frac)


def curve(sec, d=None, mode="sag", nstep=120, dk=0.025, tmin_frac=0.2):
    """Full moment-curvature curve for one realisation."""
    N = sec["z"].shape[0]
    d = np.zeros(N) if d is None else np.asarray(d, dtype=np.float64)
    sgn = 1.0 if mode == "sag" else -1.0
    kY = kappa_yield(sec)
    ck = np.zeros(nstep)
    cm = np.zeros(nstep)
    Mu, Ku = _one(d, sgn, kY, nstep, dk, *_args(sec), tmin_frac, ck, cm)
    return ck, cm, Mu, Ku


def element_state(sec, d, kap, mode="sag", tmin_frac=0.2):
    """Element relative strains, stresses and normalised peak-capacity usage at curvature kap."""
    from .les import les as _les
    sgn = 1.0 if mode == "sag" else -1.0
    a = _args(sec)
    kind, stype, E, sy, s, b, tp0, hw, tw0, bf, tf0, l, lp, z = a
    tp, tw, tf, A, sET = _prep(np.asarray(d, float), kind, stype, E, sy, s, b, tp0, hw, tw0, bf, tf0, l, tmin_frac)
    zna = _solve_na((A * z).sum() / A.sum(), kap, sgn, z.min(), z.max(), z, kind, stype, E, sy, s, b, tp, hw, tw, bf, tf, l, lp, sET, A)
    e = sgn * kap * (z - zna) * E / sy
    return e, zna, (tp, tw, tf, A, sET)
