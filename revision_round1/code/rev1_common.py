"""Shared set-up for the revision-round-1 runs. Imports the ORIGINAL, unmodified hgrf
library and run_all configuration (seeds, cases) from ../../code."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
def _find_code():
    d = HERE
    for _ in range(6):
        d = os.path.dirname(d)
        if os.path.isdir(os.path.join(d, "code", "hgrf")):
            return os.path.join(d, "code")
    raise RuntimeError("cannot locate the production package code/hgrf above " + HERE)
CODE = os.environ.get("HGRF_CODE_DIR") or _find_code()
sys.path.insert(0, CODE)
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(HERE, ".nbcache"))
import run_all as RA                      # CFG, sec, loads, seed_of, run_block, cases
from hgrf import smith, rf, reliability as rl, fpso
RES = os.path.abspath(os.path.join(HERE, "..", "results"))
os.makedirs(RES, exist_ok=True)
