"""Representative (author-defined) Suezmax-class converted-FPSO double-hull midship
section.  ALL scantlings are representative and author-defined (no vessel data).
Units: mm, MPa.  Coordinates: y transverse (port negative), z above baseline.

Corrosion additions tc (mm) are assigned per member group following the
compartment logic of IACS CSR Pt 1 Ch 3 Sec 3 (tc = tc1 + tc2 + 0.5 mm reserve);
see TABLE_TC and the manuscript table for the values used.
"""
import numpy as np
from .benchmarks import _empty, add, finalize

E = 206000.0
AH32, AH36 = 315.0, 355.0

L, B, D, CB = 264.0e3, 48.0e3, 23.2e3, 0.84      # mm except CB
HDB, WDS, RBILGE = 2600.0, 2400.0, 2400.0
FRAME = 4800.0                                   # web-frame spacing = longitudinal span
GIRDERS = (0.0, 5400.0, 10800.0, 16200.0)        # +/- (plus inner-side line)
STRINGERS = (7800.0, 13000.0, 18200.0)

# member groups: plate t, stiffener (stype, hw, tw, bf, tf), grade, nominal spacing, tc
G = {
 "deck_wing":  dict(t=22.0, st=(1, 450, 12, 150, 22), sy=AH36, sp=900, tc=3.5),
 "deck_cargo": dict(t=22.0, st=(1, 450, 12, 150, 22), sy=AH36, sp=900, tc=2.5),
 "bottom":     dict(t=19.5, st=(1, 450, 12, 150, 20), sy=AH36, sp=900, tc=2.7),
 "innerbot":   dict(t=18.0, st=(1, 350, 11, 125, 16), sy=AH36, sp=900, tc=2.7),
 "side":       dict(t=17.5, st=(1, 350, 11, 100, 16), sy=AH32, sp=850, tc=2.7),
 "innerside":  dict(t=16.0, st=(1, 300, 11, 100, 15), sy=AH32, sp=850, tc=2.4),
 "clbhd":      dict(t=16.0, st=(1, 300, 11, 100, 15), sy=AH32, sp=850, tc=1.9),
 "girder_cl":  dict(t=20.0, sy=AH32, sp=900, tc=2.9),
 "girder":     dict(t=16.0, sy=AH32, sp=900, tc=2.9),
 "stringer":   dict(t=14.0, sy=AH32, sp=900, tc=2.9),
 "bilge":      dict(t=19.5, sy=AH32, tc=2.7),
}
TABLE_TC = {k: v["tc"] for k, v in G.items()}


def _panel(sec, p0, p1, grp, tag):
    """Longitudinally stiffened straight panel between hard corners p0,p1.
    Returns half-spacing strip widths given to the two hard corners."""
    g = G[grp]
    W = float(np.hypot(p1[0] - p0[0], p1[1] - p0[1]))
    n = max(int(round(W / g["sp"])) - 1, 0)
    s = W / (n + 1)
    stype, hw, tw, bf, tf = g["st"]
    for j in range(n):
        f = (j + 1) / (n + 1)
        y = p0[0] + f * (p1[0] - p0[0])
        z = p0[1] + f * (p1[1] - p0[1])
        add(sec, kind=0, stype=stype, E=E, sy=g["sy"], b=s, s=s, tp=g["t"], hw=hw, tw=tw,
            bf=bf, tf=tf, l=FRAME, lp=FRAME, z=z, y=y, tag=tag)
    return s / 2.0


def _corner(sec, y, z, pieces, tag="corner"):
    for (w, t, sy) in pieces:
        add(sec, kind=2, E=E, sy=sy, b=w, tp=t, s=w, l=FRAME, lp=FRAME, z=z, y=y, tag=tag)


def _web(sec, p0, p1, grp, tag, nstrip):
    """Unstiffened-longitudinally (transversely framed) plate member, e.g. girder or
    stringer web, between hard corners.  20 t at each end go to the hard corners."""
    g = G[grp]
    W = float(np.hypot(p1[0] - p0[0], p1[1] - p0[1]))
    hc = min(20.0 * g["t"], 0.25 * W)
    Wp = W - 2 * hc
    for j in range(nstrip):
        f = (hc + (j + 0.5) * Wp / nstrip) / W
        add(sec, kind=1, E=E, sy=g["sy"], b=Wp / nstrip, s=g["sp"], tp=g["t"], l=FRAME,
            lp=W, z=p0[1] + f * (p1[1] - p0[1]), y=p0[0] + f * (p1[0] - p0[0]), tag=tag)
    return hc


def build(nstrip=4, nbilge=4):
    sec = _empty()
    YB, YI = B / 2, B / 2 - WDS
    corners = {}                                      # (y,z) -> list of pieces

    def C(y, z, w, grp):
        corners.setdefault((round(y, 1), round(z, 1)), []).append((w, G[grp]["t"], G[grp]["sy"]))

    for sgn in (-1.0, 1.0):
        # deck
        w = _panel(sec, (sgn * YB, D), (sgn * YI, D), "deck_wing", "deck")
        C(sgn * YB, D, w, "deck_wing"); C(sgn * YI, D, w, "deck_wing")
        w = _panel(sec, (sgn * YI, D), (0.0, D), "deck_cargo", "deck")
        C(sgn * YI, D, w, "deck_cargo"); C(0.0, D, w, "deck_cargo")
        # outer bottom and inner bottom between girders
        ys = list(GIRDERS) + [YI]
        for a, b_ in zip(ys[:-1], ys[1:]):
            w = _panel(sec, (sgn * a, 0.0), (sgn * b_, 0.0), "bottom", "bottom")
            C(sgn * a, 0.0, w, "bottom"); C(sgn * b_, 0.0, w, "bottom")
            w = _panel(sec, (sgn * a, HDB), (sgn * b_, HDB), "innerbot", "innerbottom")
            C(sgn * a, HDB, w, "innerbot"); C(sgn * b_, HDB, w, "innerbot")
        # girders (CL girder added once below) incl. inner-side line girder
        for yg in list(GIRDERS[1:]) + [YI]:
            hc = _web(sec, (sgn * yg, 0.0), (sgn * yg, HDB), "girder", "girder", nstrip)
            C(sgn * yg, 0.0, hc, "girder"); C(sgn * yg, HDB, hc, "girder")
        # bilge arc (centre at (YI, RBILGE)), elasto-plastic segments
        th = np.linspace(-np.pi / 2, 0.0, nbilge + 1)
        arc = RBILGE * (np.pi / 2) / nbilge
        for k in range(nbilge):
            tm = 0.5 * (th[k] + th[k + 1])
            add(sec, kind=2, E=E, sy=G["bilge"]["sy"], b=arc, tp=G["bilge"]["t"], s=arc, l=FRAME,
                lp=FRAME, z=RBILGE + RBILGE * np.sin(tm), y=sgn * (YI + RBILGE * np.cos(tm)), tag="bilge")
        # side shell and inner side, split by stringers
        zs_side = [RBILGE] + list(STRINGERS) + [D]
        zs_in = [HDB] + list(STRINGERS) + [D]
        for a, b_ in zip(zs_side[:-1], zs_side[1:]):
            w = _panel(sec, (sgn * YB, a), (sgn * YB, b_), "side", "side")
            C(sgn * YB, a, w, "side"); C(sgn * YB, b_, w, "side")
        for a, b_ in zip(zs_in[:-1], zs_in[1:]):
            w = _panel(sec, (sgn * YI, a), (sgn * YI, b_), "innerside", "innerside")
            C(sgn * YI, a, w, "innerside"); C(sgn * YI, b_, w, "innerside")
        for zst in STRINGERS:
            hc = _web(sec, (sgn * YI, zst), (sgn * YB, zst), "stringer", "stringer", max(nstrip // 2, 1))
            C(sgn * YI, zst, hc, "stringer"); C(sgn * YB, zst, hc, "stringer")
    # centre-line girder and centre-line longitudinal bulkhead
    hc = _web(sec, (0.0, 0.0), (0.0, HDB), "girder_cl", "girder", nstrip)
    C(0.0, 0.0, hc, "girder_cl"); C(0.0, HDB, hc, "girder_cl")
    w = _panel(sec, (0.0, HDB), (0.0, D), "clbhd", "clbhd")
    C(0.0, HDB, w, "clbhd"); C(0.0, D, w, "clbhd")
    for (y, z), pcs in corners.items():
        _corner(sec, y, z, pcs)
    out = finalize(sec)
    out["tc"] = _tc_of(out)
    return out


def _tc_of(sec):
    tc = np.zeros(len(sec["z"]))
    for i, (tag, y, z) in enumerate(zip(sec["tag"], sec["y"], sec["z"])):
        if tag == "deck":
            tc[i] = G["deck_wing"]["tc"] if abs(y) > B / 2 - WDS + 1 else G["deck_cargo"]["tc"]
        elif tag == "bottom":
            tc[i] = G["bottom"]["tc"]
        elif tag == "innerbottom":
            tc[i] = G["innerbot"]["tc"]
        elif tag == "side":
            tc[i] = G["side"]["tc"]
        elif tag == "innerside":
            tc[i] = G["innerside"]["tc"]
        elif tag == "clbhd":
            tc[i] = G["clbhd"]["tc"]
        elif tag in ("girder", "stringer"):
            tc[i] = G["girder"]["tc"]
        elif tag == "bilge":
            tc[i] = G["bilge"]["tc"]
        else:  # hard corner: by location
            if abs(z - D) < 1:
                tc[i] = G["deck_wing"]["tc"] if abs(y) > B / 2 - WDS - 1 else G["deck_cargo"]["tc"]
            elif abs(z) < 1:
                tc[i] = G["bottom"]["tc"]
            elif abs(z - HDB) < 1:
                tc[i] = G["innerbot"]["tc"]
            elif abs(abs(y) - B / 2) < 1:
                tc[i] = G["side"]["tc"]
            elif abs(y) < 1:
                tc[i] = G["clbhd"]["tc"]
            else:
                tc[i] = G["innerside"]["tc"]
    return tc


def props(sec, d=None):
    """Elastic section properties (gross or reduced): area, NA, I, Z_deck, Z_bottom."""
    d = np.zeros(len(sec["z"])) if d is None else d
    tp = np.maximum(sec["tp"] - d, 0.2 * sec["tp"])
    tw = np.where(sec["tw"] > 0, np.maximum(sec["tw"] - d, 0.2 * sec["tw"]), 0)
    tf = np.where(sec["tf"] > 0, np.maximum(sec["tf"] - d, 0.2 * sec["tf"]), 0)
    # element centroid offsets for stiffeners ignored for NA (lumped at plate line)
    A = sec["b"] * tp + sec["hw"] * tw + sec["bf"] * tf
    z = sec["z"]
    zna = (A * z).sum() / A.sum()
    # own inertia of vertical plate strips (sides, bulkheads, girders) approximated
    vert = np.isin(sec["tag"], ["side", "innerside", "clbhd", "girder"])
    Iown = np.where(vert, tp * sec["b"] ** 3 / 12.0, 0.0)
    I = (A * (z - zna) ** 2).sum() + Iown.sum()
    return dict(A=A.sum(), zna=zna, I=I, Zd=I / (D - zna), Zb=I / zna)


def rule_loads():
    """IACS UR S11 / S7 rule wave and minimum still-water bending moments [N mm]."""
    Lm, Bm = L / 1e3, B / 1e3
    Cw = 10.75 - ((300.0 - Lm) / 100.0) ** 1.5
    Mw_hog = 190.0 * Cw * Lm ** 2 * Bm * CB * 1e-3          # kN m
    Mw_sag = 110.0 * Cw * Lm ** 2 * Bm * (CB + 0.7) * 1e-3   # kN m (magnitude)
    Mtot = 175.0 * Cw * Lm ** 2 * Bm * (CB + 0.7) * 1e-3      # kN m
    Zmin = Cw * Lm ** 2 * Bm * (CB + 0.7) * 1e-6              # m^3 (k = 1)
    k = 1e6  # kN m -> N mm
    return dict(Cw=Cw, Mw_hog=Mw_hog * k, Mw_sag=Mw_sag * k, Msw_hog=(Mtot - Mw_hog) * k,
                Msw_sag=(Mtot - Mw_sag) * k, Zmin_mild=Zmin)
