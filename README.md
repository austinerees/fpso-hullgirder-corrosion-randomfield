# Spatially correlated corrosion and the residual strength and reliability of an ageing FPSO hull girder

Code, input decks and result data for:

> Elakpa, A.A.; Morrison, I. *Effect of Spatially Correlated Corrosion Wastage on the Residual Ultimate Strength and Reliability of an Ageing Floating Production, Storage and Offloading Hull Girder.* Pomorstvo – Scientific Journal of Maritime Research (under review).

The study models the corrosion wastage of a generic converted Suezmax tanker-type FPSO midship section as a two-level lognormal random field. A vessel-wide corrosion-rate factor *G* multiplies a spatial factor *S* with correlation length *L*c. Each realisation is analysed with Smith's progressive-collapse method using IACS CSR load–end-shortening curves. The capacity samples feed an annual reliability analysis (kernel density, FORM and importance sampling).

## Repository layout

| Folder | Contents |
|---|---|
| `code/` | Python package `hgrf` (Smith solver, CSR LES curves, random field, reliability) and the production scripts (`run_all.py`, `stage2_checks.py`, `analyses_extra.py`, `robustness_kd*.py`) with cached results in `code/results/` |
| `revision_round1/code/` | Revision-round scripts: reproduction check, extended *L*c sweep (15, 20, 50, 100 m), 50 000-sample tail verification, compilation, and the figures of the revised manuscript |
| `revision_round1/results/` | Revision results (JSON, NPZ, NPY, logs) |
| `revision_round1/figures/` | Figures 1–6, 8, 9 and B.1 of the revised manuscript (SVG, PDF, 600 dpi PNG and TIFF) |
| `matlab/` | Independent MATLAB R2024b implementation (GNU Octave compatible), CalculiX and code_aster finite-element decks (`matlab/fe/runs/`), and MATLAB results |

## Reproduce

Python (3.10–3.13):

```bash
cd code
pip install -r requirements.txt
bash reproduce_all.sh                 # main study; cached Monte Carlo blocks are reused if present
cd ../revision_round1/code
python rev1_00_reproduce.py           # bit-level reproduction check of cached cases
python rev1_01_extended_sweep.py      # Lc = 15, 20, 50, 100 m
python rev1_02_tail_verification.py   # N = 50 000 tail check (Appendix B)
python rev1_03_compile.py             # -> ../results/rev1_compiled.json
python rev1_04_figures.py             # Figures 5, 6, 8, 9
python rev1_05_tail_figure.py         # Figure B.1
python rev1_fig01_workflow.py; python rev1_fig02_midship_drawing.py; python rev1_fig03_04.py
```

Delete `code/results/block_*` to force the Monte Carlo blocks to be recomputed. All random seeds are fixed.

MATLAB: open `matlab/` and run `RUN_ALL` (see `matlab/README_MATLAB.md`).

## Inputs that users may replace

The midship scantlings (`code/hgrf/fpso.py`, `matlab/core/hg_fpso_section.m`) are author-defined for a generic hull. The wastage statistics (`delta_G`, `delta_S`), the linear age model and the Gulf of Guinea wave-load factor `f_env` are literature-based inputs. Statistics fitted to operator thickness-gauging data can replace them.

## Licence

Source code: MIT licence (`LICENSE`). Data and figures: CC BY 4.0. Please cite the paper (see `CITATION.cff`) when you use this material.

## Contact

Augustine Ada Elakpa, Department of Marine and Offshore Engineering, Rivers State University, Port Harcourt, Nigeria – augustine.elakpa@ust.edu.ng – ORCID 0009-0006-3432-4443
