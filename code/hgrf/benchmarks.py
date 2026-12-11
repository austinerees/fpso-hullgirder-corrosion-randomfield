"""Validation benchmark: Nishihara (1983) MST-3 box girder.

Data as reported in the open-access re-analysis by Shi et al. (2023),
J. Mar. Sci. Eng. 11(2):373, doi:10.3390/jmse11020373: square section with
identical stiffened panels on all four sides, plate t = 3.05 mm, flat-bar
stiffeners 50 x 3.05 mm at 180 mm spacing, frame span 540 mm,
sigma_Y = 278 MPa, E = 206 000 MPa, nu = 0.3; test Mu = 5.88e8 N mm (sagging,
four-point bending).  Overall breadth = depth = 720 mm (four 180-mm bays per
side) -- see README note (dimension inferred from spacing and square section).
"""
import numpy as np


def _empty():
    return {k: [] for k in ("kind", "stype", "E", "sy", "b", "tp", "hw", "tw", "bf",
                            "tf", "l", "lp", "s", "z", "y", "tag")}


def add(sec, **kw):
    for k in sec:
        sec[k].append(kw.get(k, 0.0 if k not in ("tag",) else ""))


def finalize(sec):
    out = {}
    for k, v in sec.items():
        if k == "tag":
            out[k] = np.array(v, dtype=object)
        elif k in ("kind", "stype"):
            out[k] = np.array(v, dtype=np.int64)
        else:
            out[k] = np.array(v, dtype=np.float64)
    return out


def mst3(B=720.0, D=720.0, s=180.0, t=3.05, hw=50.0, tw=3.05, l=540.0, sy=278.0, E=206000.0):
    sec = _empty()
    nb = int(round(B / s)) - 1
    nd = int(round(D / s)) - 1
    # deck (z=D) and bottom (z=0): stiffeners point inward
    for zz, tag in ((D, "deck"), (0.0, "bottom")):
        for j in range(nb):
            y = -B / 2 + s * (j + 1)
            add(sec, kind=0, stype=0, E=E, sy=sy, b=s, s=s, tp=t, hw=hw, tw=tw, l=l, lp=l, z=zz, y=y, tag=tag)
    for yy in (-B / 2, B / 2):
        for j in range(nd):
            zz = s * (j + 1)
            add(sec, kind=0, stype=0, E=E, sy=sy, b=s, s=s, tp=t, hw=hw, tw=tw, l=l, lp=l, z=zz, y=yy, tag="side")
    # hard corners: half bay of each joining plate
    for zz in (0.0, D):
        for yy in (-B / 2, B / 2):
            add(sec, kind=2, E=E, sy=sy, b=s, tp=t, s=s, l=l, lp=l, z=zz, y=yy, tag="corner")
    return finalize(sec)
