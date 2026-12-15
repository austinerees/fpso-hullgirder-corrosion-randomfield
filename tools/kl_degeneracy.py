"""Why does the synchronised re-run reproduce Table 5 exactly at Lc = 0, 10 m and inf but only to ~0.1 % at 2 m?
Check for (near-)degenerate KL eigenvalues: eigenvectors of repeated eigenvalues are not unique, so the
retained basis (and hence each realisation) depends on the LAPACK build used by numpy.
Also compares the stored main-run samples (results/mc_samples.npz) with a fresh evaluation on this machine."""
import sys, numpy as np
import os, pathlib
CODE = pathlib.Path(__file__).resolve().parents[1] / "code"; sys.path.insert(0, str(CODE)); os.chdir(CODE)
from hgrf import fpso
sec = fpso.build(); y, z = sec["y"], sec["z"]
P = np.column_stack([y, z]) / 1e3
Dm = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
for Lc in (2.0, 10.0):
    C = np.exp(-Dm / Lc); w, V = np.linalg.eigh(C); w = w[::-1]
    K = int(np.searchsorted(np.cumsum(w) / w.sum(), 0.95) + 1)
    gaps = np.abs(np.diff(w[:K + 1])) / w[:K]
    print(f"Lc={Lc}: K={K}, smallest relative eigen-gaps among retained modes: {np.sort(gaps)[:5]}")
MC = np.load("results/mc_samples.npz")
keys = [k for k in MC.files if k.startswith("base__age__25__sag__")]
print("stored keys:", keys)
