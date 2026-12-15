"""Cross-platform one-command reproduction (Windows / Linux / macOS).

    python reproduce_all.py            # FULL: recompute everything from scratch (~35-60 min, 2+ cores)
    python reproduce_all.py --cached   # reuse results/ shipped with the package; regenerate figures + manuscript (~3 min)
    python reproduce_all.py --no-docs  # skip the Word manuscript build (needs Node.js + npm package 'docx')
"""
import os, subprocess, sys, glob, shutil, time
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
PY = sys.executable
cached = "--cached" in sys.argv; docs = "--no-docs" not in sys.argv


def run(script, env_extra=None, cwd=HERE):
    env = dict(os.environ, **(env_extra or {}))
    t = time.time(); print(f"\n=== {script} {env_extra or ''}", flush=True)
    subprocess.run([PY] + script.split(), cwd=cwd, env=env, check=True)
    print(f"    done in {time.time()-t:.0f} s", flush=True)


if not cached:
    for f in glob.glob("results/block_*") + glob.glob("results/summary.json") + glob.glob("results/mc_samples.npz"):
        os.remove(f)
    run("stage2_checks.py")                       # Table 4, A.1, A.2, Fig A.1 data
    run("run_all.py")                             # all Monte Carlo cases + reliability -> results/summary.json
    run("analyses_extra.py")                      # patch scenarios + collapse sequences -> results/extra.json
    run("robustness_kd.py", {"HGRF_PLATE_KD": "1.00", "NUMBA_CACHE_DIR": os.path.join(HERE, ".nb_kd100")})
    run("robustness_kd.py", {"HGRF_PLATE_KD": "0.75", "NUMBA_CACHE_DIR": os.path.join(HERE, ".nb_kd075")})
run("make_figures.py")                            # ../figures/*.tiff|pdf|png
run("make_graphical_abstract.py")
if docs and os.path.isdir(os.path.join(HERE, "..", "manuscript_src")):   # manuscript sources are not in the public repository
    ms = os.path.join(HERE, "..", "manuscript_src")
    if shutil.which("node"):
        run("make_manuscript.py", cwd=ms); run("quality_checks.py", cwd=ms); run("make_package_docs.py", cwd=ms)
    else:
        print("Node.js not found: skipping the .docx manuscript build (figures and all numbers are already reproduced).")
print("\nAll done.")
