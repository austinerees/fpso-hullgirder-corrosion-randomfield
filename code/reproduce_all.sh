#!/usr/bin/env bash
# Reproduces every number, table and figure of the manuscript (about 35 min on 2 CPU cores).
set -e
cd "$(dirname "$0")"
python stage2_checks.py      # verification, validation (MST-3), discretisation, KL, MC convergence
python run_all.py            # production Monte Carlo + reliability (resumable; cached blocks in results/)
python analyses_extra.py     # patch scenarios and element-collapse sequences
python make_figures.py       # figures/ (TIFF 300 ppi, PDF, PNG)
HGRF_PLATE_KD=1.00 NUMBA_CACHE_DIR=.nb_kd100 python robustness_kd.py   # Table A.3 (reference)
HGRF_PLATE_KD=0.75 NUMBA_CACHE_DIR=.nb_kd075 python robustness_kd.py   # Table A.3 (bias-corrected)
python make_graphical_abstract.py
# (the manuscript build step is not part of the public repository)
