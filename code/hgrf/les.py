"""IACS CSR (Pt 1 Ch 5 App 2) load-end-shortening (LES) curves, numba-compiled.

Conventions: relative strain eps = eps_E/eps_Y; compression positive in the
buckling formulae; tension handled as elasto-perfectly-plastic.  All lengths in
mm, stresses in MPa (N/mm^2).

Element kinds
  0 : stiffener element (longitudinal + attached plating of width s)
  1 : plate element, transversely framed (CSR sigma_CR5 formula)
  2 : hard corner / elasto-plastic element
Stiffener types (stype): 0 flat bar, 1 flanged (tee/angle, flange symmetric)
"""
import math
import os
import numpy as np
from numba import njit

# Optional knock-down of the CSR plate effective-width factor (robustness study only; default 1.0 = CSR).
PLATE_KD = float(os.environ.get("HGRF_PLATE_KD", "1.0"))

PI2 = math.pi ** 2


@njit(cache=True)
def jo(sE, sy, e):
    """CSR Johnson-Ostenfeld-type critical stress at relative strain e>0."""
    if sE <= 0.5 * sy * e:
        return sE / e
    return sy * (1.0 - sy * e / (4.0 * sE))


@njit(cache=True)
def sigma_ET(E, s, tp, hw, tw, bf, tf, l, stype, kp=0.1):
    """Elastic torsional (tripping) buckling stress, IACS UR S11-type formula.
    kp: degree of plate rotational restraint (UR S11 lower bound 0.1 used)."""
    if stype == 0:
        Ip = hw ** 3 * tw / 3.0
        It = hw * tw ** 3 / 3.0 * (1.0 - 0.63 * tw / hw)
        Iw = hw ** 3 * tw ** 3 / 36.0
    else:
        Ip = hw ** 3 * tw / 3.0 + hw ** 2 * bf * tf
        It = hw * tw ** 3 / 3.0 + bf * tf ** 3 / 3.0 * (1.0 - 0.63 * tf / bf)
        Iw = tf * bf ** 3 * hw ** 2 / 12.0
    C = kp * E * tp ** 3 / (3.0 * s) / (1.0 + 1.33 * kp * hw * tp ** 3 / (s * tw ** 3))
    K = C * l ** 4 / (math.pi ** 4 * E * Iw)
    best = 1e30
    for m in range(1, 60):
        v = m * m + K / (m * m)
        if v < best:
            best = v
    return (PI2 * E * Iw / l ** 2 * best + 0.385 * E * It) / Ip


@njit(cache=True)
def sigma_E1(E, s, tp, hw, tw, bf, tf, l, bE1):
    """Euler column buckling stress of stiffener with effective plating bE1."""
    Ap = bE1 * tp
    Aw = hw * tw
    Af = bf * tf
    A = Ap + Aw + Af
    zp = 0.5 * tp
    zw = tp + 0.5 * hw
    zf = tp + hw + 0.5 * tf
    zc = (Ap * zp + Aw * zw + Af * zf) / A
    I = (bE1 * tp ** 3 / 12.0 + Ap * (zp - zc) ** 2 + tw * hw ** 3 / 12.0
         + Aw * (zw - zc) ** 2 + bf * tf ** 3 / 12.0 + Af * (zf - zc) ** 2)
    return PI2 * E * I / (A * l * l)


@njit(cache=True)
def les_comp(e, kind, stype, E, sy, s, tp, hw, tw, bf, tf, l, lp, sET):
    """Compressive average stress (>0) at relative compressive strain e>0."""
    phi = e if e < 1.0 else 1.0
    if kind == 2:
        return phi * sy
    beta = s / tp * math.sqrt(e * sy / E)
    if beta > 1.25:
        cpf = PLATE_KD * (2.25 / beta - 1.25 / beta ** 2)
    else:
        cpf = PLATE_KD * 1.0 if PLATE_KD < 1.0 and beta > 1.0 else 1.0
    if kind == 1:
        # transversely framed plating: s = breadth along load, lp = long side
        r = s / lp
        v = r * cpf + 0.1 * (1.0 - r) * (1.0 + 1.0 / beta ** 2) ** 2
        if v > 1.0:
            v = 1.0
        return phi * sy * v
    # stiffener element
    As = hw * tw + bf * tf
    Ap = s * tp
    bE1 = s / beta if beta > 1.0 else s
    bE = s * cpf
    sCP = sy * cpf
    # beam-column
    sE1 = sigma_E1(E, s, tp, hw, tw, bf, tf, l, bE1)
    sCR = phi * jo(sE1, sy, e) * (As + bE * tp) / (As + Ap)
    # torsional
    v2 = phi * (As * jo(sET, sy, e) + Ap * sCP) / (As + Ap)
    if v2 < sCR:
        sCR = v2
    if stype == 1:
        bw = hw / tw * math.sqrt(e * sy / E)
        hwe = hw * (2.25 / bw - 1.25 / bw ** 2) if bw > 1.25 else hw
        v3 = phi * sy * (bE * tp + hwe * tw + bf * tf) / (Ap + hw * tw + bf * tf)
    else:
        sE4 = 160000.0 * (E / 206000.0) * (tw / hw) ** 2
        v3 = phi * (As * jo(sE4, sy, e) + Ap * sCP) / (As + Ap)
    if v3 < sCR:
        sCR = v3
    cap = phi * sy
    return sCR if sCR < cap else cap


@njit(cache=True)
def les(e, kind, stype, E, sy, s, tp, hw, tw, bf, tf, l, lp, sET):
    """Signed average stress, compression positive, tension negative."""
    if e >= 0.0:
        if e == 0.0:
            return 0.0
        return les_comp(e, kind, stype, E, sy, s, tp, hw, tw, bf, tf, l, lp, sET)
    return -sy * (-e if -e < 1.0 else 1.0)
