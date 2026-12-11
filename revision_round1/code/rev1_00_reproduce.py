"""Step 0: verify that the unmodified solver reproduces cached production samples bit-for-bit."""
import json, time, numpy as np
from rev1_common import RA, smith, rf, RES, CODE
import os
z = np.load(os.path.join(CODE, "results", "block_base.npz"))
zp = np.load(os.path.join(CODE, "results", "block_pureSpatial.npz"))
checks = [("base", "age", 25, "sag", 2.0, z), ("base", "age", 25, "hog", np.inf, z),
          ("base", "A", 0.3, "sag", 10.0, z), ("pureSpatial", "age", 25, "sag", 10.0, zp)]
out = []
for tag, basis, lev, mode, Lc, store in checks:
    dG, dS = (RA.CFG["delta_G"], RA.CFG["delta_S"]) if tag == "base" else (0.0, 0.5)
    mm = [c[2] for c in RA.cases() if c[0] == basis and float(c[1]) == float(lev)][0]
    levkey = [c[1] for c in RA.cases() if c[0] == basis and float(c[1]) == float(lev)][0]
    sd = RA.seed_of(tag, basis, levkey, Lc)
    t0 = time.time()
    d, info = rf.hierarchical_wastage(mm, RA.y, RA.z, Lc, RA.CFG["N"], sd, dG, dS, RA.tp, "exp",
                                      RA.CFG["energy"], RA.CFG["cap"])
    Mu = smith.ultimate(RA.sec, d, mode=mode)[0].astype(np.float32)
    key = f"{tag}__{basis}__{levkey}__{mode}__{Lc}"
    ref = store[key]
    rel = float(np.max(np.abs(Mu.astype(float) - ref) / ref))
    out.append(dict(key=key, max_rel_diff=rel, mean_new=float(Mu.mean()), mean_cached=float(ref.mean()),
                    cov_new=float(Mu.std() / Mu.mean()), cov_cached=float(ref.std() / ref.mean()),
                    seconds=time.time() - t0))
    print(out[-1], flush=True)
json.dump(out, open(os.path.join(RES, "rev1_00_reproduction_check.json"), "w"), indent=1)
