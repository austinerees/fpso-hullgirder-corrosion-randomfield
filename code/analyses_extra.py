"""Deterministic patch scenarios and element-collapse sequences (writes results/extra.json)."""
import json, sys
import numpy as np
sys.path.insert(0, ".")
from hgrf import fpso, smith, rf, les

sec = fpso.build()
y, z, tc, tp = sec["y"], sec["z"], sec["tc"], sec["tp"]
A0 = sec["b"] * sec["tp"] + sec["hw"] * sec["tw"] + sec["bf"] * sec["tf"]
D = fpso.D


def patch(m, region, width, k_in=2.0):
    """Wastage concentrated (k_in x mean) in a girth window; total steel loss preserved."""
    if region == "deck_centre":
        inside = (np.abs(z - D) < 1) & (np.abs(y) <= width * 500)
    elif region == "deck_side":
        inside = (np.abs(z - D) < 1) & (np.abs(y) >= fpso.B / 2 - width * 1000)
    elif region == "bottom_centre":
        inside = (np.abs(z) < 1) & (np.abs(y) <= width * 500)
    elif region == "sheerstrake":
        inside = (np.abs(np.abs(y) - fpso.B / 2) < 1) & (z >= D - width * 1000)
    else:
        raise ValueError(region)
    w = A0 * m
    k_out = (w.sum() - k_in * w[inside].sum()) / w[~inside].sum()
    d = np.where(inside, k_in * m, max(k_out, 0.0) * m)
    return d, int(inside.sum())


def element_peaks(sec, d):
    kind, stype = sec["kind"], sec["stype"]
    tp_, tw_, tf_, A, sET = smith._prep(d, kind, stype, sec["E"], sec["sy"], sec["s"], sec["b"], sec["tp"],
                                        sec["hw"], sec["tw"], sec["bf"], sec["tf"], sec["l"], 0.2)
    eg = np.linspace(0.02, 4.0, 400)
    epk = np.empty(len(kind))
    for i in range(len(kind)):
        sv = [les.les_comp(e, kind[i], stype[i], sec["E"][i], sec["sy"][i], sec["s"][i], tp_[i], sec["hw"][i],
                           tw_[i], sec["bf"][i], tf_[i], sec["l"][i], sec["lp"][i], sET[i]) for e in eg]
        sv = np.array(sv)
        j = int(np.argmax(sv))
        epk[i] = eg[j] if sv[j] < 0.999 * sec["sy"][i] else 1.0
    return epk


def collapse_sequence(d, mode):
    k, m, Mu, Ku = smith.curve(sec, d, mode=mode, nstep=200, dk=0.015)
    epk = element_peaks(sec, d)
    first = np.full(len(z), np.nan)
    for kap in k:
        e, zna, _ = smith.element_state(sec, d, kap, mode)
        hit = np.isnan(first) & (((e > 0) & (e >= epk)) | ((e < 0) & (e <= -1.0)))
        first[hit] = kap
    return dict(k=k.tolist(), m=m.tolist(), Mu=float(Mu), Ku=float(Ku), first=np.nan_to_num(first, nan=-1).tolist())


if __name__ == "__main__":
    out = {"patch": []}
    m = tc * (25 - 7.5) / 17.5
    for mode in ("sag", "hog"):
        Mu_uni = smith.ultimate(sec, m[None, :], mode=mode)[0][0]
        regs = ("deck_centre", "deck_side", "sheerstrake") if mode == "sag" else ("bottom_centre",)
        for reg in regs:
            for W in (1, 2, 5, 10, 20):
                for kin in (1.5, 2.0, 3.0):
                    d, n_in = patch(m, reg, W, kin)
                    Mu = smith.ultimate(sec, d[None, :], mode=mode)[0][0]
                    out["patch"].append(dict(mode=mode, region=reg, width=W, k_in=kin, n_in=n_in,
                                             ratio=float(Mu / Mu_uni)))
    # collapse sequences: worst / best realisation of base case, age 25, Lc = 2 m, sag & hog
    out["seq"] = {}
    for mode in ("sag", "hog"):
        d, _ = rf.hierarchical_wastage(m, y, z, 2.0, 2000, 424242, 0.3, 0.4, tp)
        Mu = smith.ultimate(sec, d, mode=mode)[0]
        iw, ib = int(np.argmin(Mu)), int(np.argmax(Mu))
        out["seq"][mode] = dict(worst=collapse_sequence(d[iw], mode), best=collapse_sequence(d[ib], mode),
                                d_worst=d[iw].tolist(), d_best=d[ib].tolist(),
                                intact=collapse_sequence(np.zeros(len(z)), mode))
        np.save(f"results/seq_d_{mode}.npy", np.vstack([d[iw], d[ib]]))
    json.dump(out, open("results/extra.json", "w"))
    print("patch ratios (min,max):", min(p["ratio"] for p in out["patch"]), max(p["ratio"] for p in out["patch"]))
