"""Common figure style (Times-type serif, STIX math) matching the published MATLAB figures."""
import glob, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
for f in glob.glob("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyretermes-*.otf"):
    fm.fontManager.addfont(f)
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "TeX Gyre Termes", "Liberation Serif"],
    "mathtext.fontset": "stix", "font.size": 9, "axes.linewidth": 0.8, "axes.labelsize": 9,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "legend.frameon": False, "legend.fontsize": 8, "svg.fonttype": "path", "pdf.fonttype": 42,
    "figure.dpi": 100, "savefig.bbox": "tight", "savefig.pad_inches": 0.03})
C = dict(blue="#2b7bba", lblue="#86bfe7", dblue="#1f4e79", orange="#e67e22", red="#c0392b",
         grey="#555555", lgrey="#bbbbbb")


def save(fig, out, name, dpi=600):
    import os
    os.makedirs(out, exist_ok=True)
    fig.savefig(f"{out}/{name}.svg")
    fig.savefig(f"{out}/{name}.png", dpi=dpi)
    fig.savefig(f"{out}/{name}.tiff", dpi=dpi, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(f"{out}/{name}.pdf")
    plt.close(fig)
