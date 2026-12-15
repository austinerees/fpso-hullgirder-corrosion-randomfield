# hgrf — random-field progressive-collapse analysis of a corroded FPSO hull girder

Code and data for the manuscript *"Effect of Spatially Correlated Corrosion Wastage on the Residual Ultimate
Strength and Reliability of an Ageing Floating Production, Storage and Offloading Hull Girder"* (Pomorstvo – Scientific Journal of Maritime Research, under review).

## One-command reproduction
```bash
pip install -r requirements.txt
bash reproduce_all.sh          # ~35 min on 2 cores; writes results/ and ../figures/
```
Delete `results/block_*.npz|json` to force the Monte Carlo blocks to be recomputed (they are cached so an
interrupted run resumes). All random seeds are fixed (derived deterministically from the case labels in
`run_all.py`; MC convergence seed 2026; reliability IS seeds 5/6/99).

## Contents
| File | Purpose |
|---|---|
| `hgrf/les.py` | IACS CSR Pt 1 Ch 5 App 2 load–end-shortening curves (beam-column, torsional, web, flat-bar, plate, hard corner) |
| `hgrf/smith.py` | Smith incremental–iterative solver (numba, parallel over realisations) |
| `hgrf/fpso.py` | Representative, author-defined Suezmax-size FPSO midship section; tc assignment; IACS rule loads |
| `hgrf/benchmarks.py` | Nishihara MST-3 box girder (data as reported by Shi et al. 2023, doi:10.3390/jmse11020373) |
| `hgrf/rf.py` | Two-level lognormal random field (KL expansion, LHS) |
| `hgrf/reliability.py` | Limit state, Gumbel annual wave moment, KDE capacity model, FORM + importance sampling |
| `stage2_checks.py` | Verification & validation (Table 4, Table A.1, A.2, Figure A.1) |
| `run_all.py` | Production study: Lc sweep, wastage levels, ages, sensitivities, reliability → `results/summary.json` |
| `analyses_extra.py` | Patch-wastage scenarios and collapse sequences → `results/extra.json` |
| `make_figures.py` | All figures → `../figures/` |
| `robustness_kd.py` | Validation-bias robustness study (Table A.3) |

## Figure / table map
Fig01 section · Fig02 realisations · Fig03 moment–curvature · Fig04 Mu bands vs Lc · Fig05 COV vs Lc ·
Fig06 histograms · Fig07 reliability · Fig08 non-conservativeness map · Fig09 collapse sequence · Fig10 patch ·
FigA1 validation/convergence. Tables 4, 5, A.1, A.2 are produced from `results/stage2_checks.json` and
`results/summary.json` (the manuscript build scripts are not in the public repository). Figure numbers above refer to the original submission; the figures of the current manuscript are in `../extended_analyses/figures/`.

## Placeholders for owner data
* `hgrf/fpso.py` – replace the representative scantlings/tc by vessel data if available.
* `run_all.py` CFG `delta_G`, `delta_S`, `LC` – replace by statistics fitted to thickness-gauging records
  (semivariogram along strakes) — **[PLACEHOLDER: operator gauging statistics]**.
* `run_all.py` CFG `F_ENV` – Gulf of Guinea wave-load factor 0.5 is an assumption — **[PLACEHOLDER: site wave statistics]**.

## Fonts
Figures request Times New Roman and fall back to the metric-compatible Liberation Serif if it is not installed;
re-running `make_figures.py` on a machine with Times New Roman produces the final-font figures.
