"""Reproduce every number, table and figure of the paper in one command (Windows / Linux / macOS).

    python reproduce_everything.py            # FULL re-computation from scratch (see REPRODUCE.md for run times)
    python reproduce_everything.py --cached   # reuse the stored results; rebuild tables, figure data and figures (~5 min)

Python steps only. The MATLAB re-implementation and the finite-element validation (Tables A.3, Figures A.2-A.4)
are run separately in MATLAB: matlab/RUN_ALL.m (see REPRODUCE.md, step 4).
"""
import glob, os, subprocess, sys, time
ROOT = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
CACHED = "--cached" in sys.argv
T0 = time.time()

def run(args, cwd, env=None):
    t = time.time(); print(f"\n=== {' '.join(args)} {env or ''}  [{os.path.relpath(cwd, ROOT)}]", flush=True)
    subprocess.run([PY] + args, cwd=cwd, check=True, env=dict(os.environ, **(env or {})))
    print(f"    done in {time.time() - t:.0f} s  (total {(time.time() - T0) / 60:.1f} min)", flush=True)

CODE = os.path.join(ROOT, "code"); REV = os.path.join(ROOT, "extended_analyses", "code"); TOOLS = os.path.join(ROOT, "tools")
RRES = os.path.join(ROOT, "extended_analyses", "results")
if not CACHED:   # remove the cached Monte Carlo results of the extended analyses so that they are recomputed
    for f in glob.glob(os.path.join(RRES, "block_*_LcExt.*")) + glob.glob(os.path.join(RRES, "tail_N*.npy")):
        os.remove(f)
# 1. main study: verification, production Monte Carlo + reliability, patches/collapse sequences, LES-bias runs
run(["reproduce_all.py", "--no-docs"] + (["--cached"] if CACHED else []), CODE)
# 1b. effective-width bias study synchronised with the base cases (Table A.4: robust_kd1.00_sync.json, robust_kd0.75_sync.json)
if not CACHED:
    for kd in ("1.00", "0.75"):
        run(["robustness_kd_sync.py"], CODE, {"HGRF_PLATE_KD": kd, "NUMBA_CACHE_DIR": os.path.join(CODE, ".nb_sync_" + kd)})
# 2. extended analyses: reproduction check, extended Lc sweep, 50 000-sample tail check, compilation, figures
steps = ["rev1_01_extended_sweep.py", "rev1_02_tail_verification.py", "rev1_03_compile.py",
         "rev1_04_figures.py", "rev1_05_tail_figure.py", "rev1_fig01_workflow.py", "rev1_fig02_midship_drawing.py", "rev1_fig03_04.py"]
if CACHED:      # quick check that this computer reproduces the stored Monte Carlo samples (4 cases)
    steps = ["rev1_00_reproduce.py"] + steps
for s in steps:
    run([s], REV)
# 3. tables (CSV) and the data file used by the MATLAB figure script (Figures 7, 10, 11, A.1)
run(["export_fig_data_sjmr.py"], TOOLS)
run(["make_tables.py"], TOOLS)
print(f"\nAll done in {(time.time() - T0) / 60:.1f} min.  Tables: tables/   Figures: extended_analyses/figures/, figures/")
