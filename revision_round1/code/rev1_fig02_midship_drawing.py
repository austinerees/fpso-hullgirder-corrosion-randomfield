"""Figure 2 (revised): (A) engineering drawing of the starboard half of the representative midship
section with dimensions, plate thicknesses, longitudinal profiles, spacings, steel grades and tanks;
(B) Smith-method discretisation of the full section.  All geometry is read from hgrf.fpso (the
solver input), so the drawing is the analysed model, not a re-typed copy."""
import os, numpy as np
from rev1_common import fpso
from figstyle import plt, save, C
import matplotlib.patches as mp
from matplotlib.lines import Line2D
OUT = os.path.join(os.path.dirname(__file__), "..", "figures")
sec = fpso.build(); G = fpso.G
B, D, HDB, WDS, R = fpso.B/1e3, fpso.D/1e3, fpso.HDB/1e3, fpso.WDS/1e3, fpso.RBILGE/1e3
YB, YI = B/2, B/2 - WDS
COL = {fpso.AH36: "#1f5fa8", fpso.AH32: "#d9822b"}
TH = 0.09            # drawing line-width scale (pt per mm thickness)

fig = plt.figure(figsize=(7.4, 8.4))
axA = fig.add_axes([0.0, 0.37, 1.0, 0.63]); axB = fig.add_axes([0.08, 0.03, 0.66, 0.31])
ax = axA
def plate(p0, p1, grp):
    g = G[grp]; ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=COL[g["sy"]], lw=g["t"]*TH, solid_capstyle="butt", zorder=3)
# plates
plate((0, D), (YI, D), "deck_cargo"); plate((YI, D), (YB, D), "deck_wing")
plate((0, 0), (YI, 0), "bottom"); plate((0, HDB), (YI, HDB), "innerbot")
th = np.linspace(-np.pi/2, 0, 60)
ax.plot(YI + R*np.cos(th), R + R*np.sin(th), color=COL[G["bilge"]["sy"]], lw=G["bilge"]["t"]*TH, zorder=3)
plate((YB, R), (YB, D), "side"); plate((YI, HDB), (YI, D), "innerside"); plate((0, HDB), (0, D), "clbhd")
plate((0, 0), (0, HDB), "girder_cl")
for yg in (5.4, 10.8, 16.2, YI):
    plate((yg, 0), (yg, HDB), "girder")
for zs in (7.8, 13.0, 18.2):
    plate((YI, zs), (YB, zs), "stringer")
# longitudinals at true scale, drawn from the solver's element list (starboard side)
nrm = {"deck": (0, -1), "bottom": (0, 1), "innerbottom": (0, -1), "side": (-1, 0), "innerside": (1, 0), "clbhd": (1, 0)}
grp_of = {"bottom": "bottom", "innerbottom": "innerbot", "side": "side", "innerside": "innerside", "clbhd": "clbhd"}
for i in np.where((sec["kind"] == 0) & (sec["y"] >= -1))[0]:
    tag = sec["tag"][i]; y, z = sec["y"][i]/1e3, sec["z"][i]/1e3
    if tag == "clbhd" and y < -0.5: continue
    if tag != "clbhd" and y <= 0: continue
    n = np.array(nrm[tag], float); t = np.array([-n[1], n[0]])
    hw, bf = sec["hw"][i]/1e3, sec["bf"][i]/1e3
    p0 = np.array([y, z]); p1 = p0 + n*hw
    col = COL[sec["sy"][i]]
    ax.plot(*zip(p0, p1), color=col, lw=sec["tw"][i]*TH*0.55, zorder=2, solid_capstyle="butt")
    ax.plot(*zip(p1 - t*bf/2, p1 + t*bf/2), color=col, lw=sec["tf"][i]*TH*0.55, zorder=2, solid_capstyle="butt")
# centre line
ax.plot([0, 0], [-1.2, D + 0.9], color="k", lw=0.6, ls=(0, (8, 2, 1.5, 2)), zorder=1)
ax.text(0, D + 1.45, "CL", ha="center", va="bottom", fontsize=8)
# ------------- dimension helpers
def dim_h(x0, x1, yv, txt, off=0.25, fs=7.5, ext_from=None):
    ax.annotate("", (x0, yv), (x1, yv), arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color="k", shrinkA=0, shrinkB=0, mutation_scale=6))
    if ext_from is not None:
        for xx in (x0, x1): ax.plot([xx, xx], [ext_from, yv + np.sign(yv - ext_from)*0.25], color="k", lw=0.35)
    ax.text(0.5*(x0+x1), yv + off, txt, ha="center", va="bottom" if off > 0 else "top", fontsize=fs)
def dim_v(y0, y1, xv, txt, side="left", fs=7.5, ext_from=None):
    ax.annotate("", (xv, y0), (xv, y1), arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color="k", shrinkA=0, shrinkB=0, mutation_scale=6))
    if ext_from is not None:
        for yy in (y0, y1): ax.plot([ext_from, xv + np.sign(xv - ext_from)*0.25], [yy, yy], color="k", lw=0.35)
    dx = -0.2 if side == "left" else 0.2
    ax.text(xv + dx, 0.5*(y0+y1), txt, ha="right" if side == "left" else "left", va="center", fontsize=fs, rotation=90 if side == "rot" else 0)
# overall dimensions
dim_h(0, YB, D + 3.0, r"$B/2$ = 24.0 m  ($B$ = 48.0 m)", ext_from=D + 0.2)
ax.annotate("", (YI, D + 1.15), (YB, D + 1.15), arrowprops=dict(arrowstyle="<|-|>", lw=0.5, color="k", shrinkA=0, shrinkB=0, mutation_scale=6))
ax.text(YI - 0.25, D + 1.15, "double side 2.4 m", ha="right", va="center", fontsize=7)
ax.plot([YI, YI], [D + 0.2, D + 1.4], color="k", lw=0.35)
dim_v(0, D, -4.0, r"$D$ = 23.2 m", ext_from=-0.1)
dim_v(0, HDB, -0.7, "2.6 m\n(double\nbottom)", fs=7, ext_from=-0.1)
for zs, z0 in ((7.8, R), (13.0, 7.8), (18.2, 13.0), (D, 18.2)):
    dim_v(z0, zs, YB + 1.1, f"{zs - z0:.1f} m", side="right", fs=7, ext_from=YB + 0.1)
for y0, y1 in ((0, 5.4), (5.4, 10.8), (10.8, 16.2), (16.2, YI)):
    dim_h(y0, y1, -1.35, f"{y1 - y0:.1f} m", off=-0.18, fs=7, ext_from=-0.05)
# bilge radius
a = np.deg2rad(-45); ax.annotate("", (YI + R*np.cos(a), R + R*np.sin(a)), (YI, R), arrowprops=dict(arrowstyle="-|>", lw=0.5, mutation_scale=6, color="k"))
ax.text(YI - 0.15, R + 0.45, r"$R$ = 2.4 m", fontsize=7, ha="right", va="bottom")
# ------------- member labels (thickness, profile, spacing, grade, tc)
def lab(txt, xy, xyt, ha="left", va="center"):
    ax.annotate(txt, xy, xyt, fontsize=7, ha=ha, va=va, arrowprops=dict(arrowstyle="-", lw=0.4, color="#333333",
                shrinkA=1, shrinkB=1), bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"), zorder=6)
lab("Deck  $t$ = 22.0 mm, AH36\nT 450×12 + 150×22,  $s$ = 900 mm\n($s$ = 800 mm over wing tank)", (7.0, D - 0.05), (2.0, D - 3.4))
lab("Centre-line bulkhead\n$t$ = 16.0 mm, AH32\nT 300×11 + 100×15, $s$ ≈ 858 mm", (0.05, 15.6), (0.9, 15.6))
lab("Inner side  $t$ = 16.0 mm, AH32\nT 300×11 + 100×15, $s$ ≈ 833–867 mm", (YI - 0.05, 9.6), (9.6, 9.6))
lab("Inner bottom  $t$ = 18.0 mm, AH36\nT 350×11 + 125×16, $s$ = 900 mm", (14.0, HDB + 0.05), (11.0, 5.8))
lab("Bottom shell  $t$ = 19.5 mm, AH36\nT 450×12 + 150×20, $s$ = 900 mm", (4.8, 0.0), (0.3, -3.3))
lab("Girders (centre / side)\n$t$ = 20.0 / 16.0 mm, AH32", (16.2, 0.8), (13.2, -3.6))
lab("Side shell  $t$ = 17.5 mm, AH32\nT 350×11 + 100×16\n$s$ ≈ 833–900 mm", (YB, 22.4), (YB + 3.6, 22.4))
lab("Side stringers ($z$ = 7.8, 13.0, 18.2 m)\n$t$ = 14.0 mm, AH32", (23.2, 18.2), (YB + 3.6, 17.4))
lab("Bilge  $t$ = 19.5 mm, AH32", (YI + R*np.cos(np.deg2rad(-30)), R + R*np.sin(np.deg2rad(-30))), (YB + 3.6, 6.0))
# tanks
ax.text(13.5, 15.0, "COT\n(cargo oil tank)", ha="center", va="center", fontsize=8.5, color="#444444")
ax.text(13.5, 1.3, "WBT", ha="center", va="center", fontsize=7.5, color="#444444")
ax.text(2.7, 1.3, "WBT", ha="center", va="center", fontsize=7.5, color="#444444")
ax.text(0.5*(YI+YB), 5.2, "WBT", ha="center", va="center", fontsize=7, color="#444444", rotation=90)
ax.text(YB + 3.6, 11.8, "Web-frame spacing (span of the\nlongitudinals) $l$ = 4.8 m, measured\nalong the ship (not visible in section)", fontsize=6.8, ha="left", va="center")
# ------------- enlarged T-bar detail (deck longitudinal) in the cargo tank
dx0, dy0, sc = 4.4, 10.0, 8.0       # origin (top of plate), scale factor (drawing m per real m)
tp, hw, tw, bf, tf = 22, 450, 12, 150, 22
def rect(x, y, w, h):
    ax.add_patch(mp.Rectangle((x, y), w, h, fc=COL[fpso.AH36], ec="k", lw=0.4, zorder=5))
k = sc/1000
rect(dx0 - 0.45*900*k, dy0, 0.9*900*k, tp*k)                   # attached plate (part of one spacing shown)
rect(dx0 - tw*k/2, dy0 - hw*k, tw*k, hw*k)                       # web
rect(dx0 - bf*k/2, dy0 - (hw + tf)*k, bf*k, tf*k)                # flange
ax.add_patch(mp.FancyBboxPatch((1.0, 3.15), 10.6, 9.45, boxstyle="round,pad=0.05", fc="none", ec="#777777", lw=0.5, ls="--", zorder=4))
ax.text(1.2, 12.45, "Detail: deck longitudinal (scale ×8)", fontsize=7, va="top", fontweight="bold")
def dd(p, q, txt, tpos, ha="left"):
    ax.annotate("", p, q, arrowprops=dict(arrowstyle="<|-|>", lw=0.4, mutation_scale=5, shrinkA=0, shrinkB=0), zorder=6)
    ax.text(*tpos, txt, fontsize=6.8, ha=ha, va="center", zorder=6)
dd((dx0 + 0.55, dy0), (dx0 + 0.55, dy0 - hw*k), r"$h_\mathrm{w}$ = 450", (dx0 + 0.7, dy0 - hw*k/2))
dd((dx0 - bf*k/2, dy0 - (hw + tf)*k - 0.35), (dx0 + bf*k/2, dy0 - (hw + tf)*k - 0.35), r"$b_\mathrm{f}$ = 150", (dx0 + bf*k/2 + 0.15, dy0 - (hw + tf)*k - 0.35))
ax.annotate(r"$t_\mathrm{w}$ = 12", (dx0 - tw*k/2, dy0 - 0.45*hw*k), (1.4, dy0 - 0.45*hw*k), fontsize=6.8, va="center",
            arrowprops=dict(arrowstyle="-|>", lw=0.4, mutation_scale=5), zorder=6)
ax.annotate(r"$t_\mathrm{f}$ = 22", (dx0 - bf*k/2, dy0 - (hw + tf/2)*k), (1.4, dy0 - (hw + tf/2)*k), fontsize=6.8, va="center",
            arrowprops=dict(arrowstyle="-|>", lw=0.4, mutation_scale=5), zorder=6)
ax.annotate(r"$t_\mathrm{p}$ = 22 (deck plate)", (dx0 + 3.2, dy0 + tp*k/2), (dx0 + 2.0, dy0 + 1.25), fontsize=6.8, va="center",
            arrowprops=dict(arrowstyle="-|>", lw=0.4, mutation_scale=5), zorder=6)
ax.text(1.2, 3.3, "Profile notation: T $h_\\mathrm{w}$×$t_\\mathrm{w}$ + $b_\\mathrm{f}$×$t_\\mathrm{f}$ (mm);\nall other longitudinals as labelled\n(Table 1)", fontsize=6.5, va="bottom")
# legend
hs = [Line2D([], [], color=COL[fpso.AH36], lw=3, label="AH36 ($\\sigma_\\mathrm{Y}$ = 355 MPa)"),
      Line2D([], [], color=COL[fpso.AH32], lw=3, label="AH32 ($\\sigma_\\mathrm{Y}$ = 315 MPa)")]
ax.legend(handles=hs, loc="lower left", bbox_to_anchor=(YB + 3.3, -1.2), bbox_transform=ax.transData, fontsize=7.5, handlelength=2.0, title="Steel grade", title_fontsize=7.5)
ax.text(-7.5, D + 4.8, "(A) Midship section, starboard half (dimensions in m; scantlings in mm; line width proportional to plate thickness)",
        fontsize=9, fontweight="bold", ha="left")
ax.set_xlim(-7.8, 40.5); ax.set_ylim(-4.6, D + 5.4); ax.set_aspect("equal"); ax.axis("off")
# ---------------- (B) Smith discretisation (full section)
ax = axB
st = {"deck": ("^", "#1f77b4", "Deck"), "bottom": ("^", "#ff7f0e", "Bottom shell"), "innerbottom": ("^", "#2ca02c", "Inner bottom"),
      "side": ("^", "#d62728", "Side shell"), "innerside": ("^", "#9467bd", "Inner side"), "clbhd": ("^", "#8c564b", "CL bulkhead"),
      "girder": ("|", "#e377c2", "Girder web strips"), "stringer": ("_", "#7f7f7f", "Stringer web strips"), "bilge": ("o", "#bcbd22", "Bilge"),
      "corner": ("s", "#17becf", "Hard corners")}
y, z = sec["y"]/1e3, sec["z"]/1e3
for tg, (mk, c, l) in st.items():
    m = sec["tag"] == tg
    ax.scatter(y[m], z[m], marker=mk, s=9 if mk not in "|_" else 22, c=c, lw=0.9 if mk in "|_" else 0, label=f"{l} ({m.sum()})", zorder=3)
ax.set_xlim(-25.5, 25.5); ax.set_ylim(-1, 24.5); ax.set_aspect("equal")
ax.set_xlabel("$y$ (m)"); ax.set_ylabel("$z$ above baseline (m)")
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=7.2, markerscale=1.3, handletextpad=0.3, labelspacing=0.35,
          title=f"Smith elements ({len(y)})", title_fontsize=7.5)
ax.set_title("(B) Smith-method discretisation", fontsize=9, fontweight="bold", loc="left")
save(fig, OUT, "Fig02_midship_drawing_and_discretisation")
print("saved")
