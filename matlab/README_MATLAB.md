# ETH_HullGirder — MATLAB + code_aster implementation

MATLAB toolbox (also runs in GNU Octave ≥ 8) that re-implements the whole study: the IACS-CSR Smith method,
two-level lognormal random-field wastage, Monte Carlo, reliability (FORM + importance sampling), every 2-D
and 3-D figure, and the nonlinear shell-FE validation. The FE validation is written for **code_aster**
(COQUE_3D, GROT_GDEP, VMIS_ISOT_LINE). A twin deck for **CalculiX** (S4, NLGEOM) is written from the same
mesh, imperfections and residual stresses. The reported FE numbers were computed with the CalculiX twin,
because code_aster was not available on the build machine. The code_aster decks are provided so the results
can be reproduced in code_aster.

## 1. Quick start on Windows (MATLAB R2024b)

1. Copy or keep the folder `<repository folder>\matlab`.
2. Start MATLAB and type:

```matlab
>> cd('<repository folder>\matlab')
>> RUN_ALL
```

3. The figures are written to `matlab\figures` (FigM01–FigM16, as TIFF at 300 ppi, PDF and PNG), and the
   tables to `matlab\results\tables\*.csv`.

Every step caches its result in `results\`. The shipped package already contains all 176 Monte Carlo
cases, so `RUN_ALL` re-does only the FE post-processing, reliability, extras, figures and tables. This takes
about 10–20 minutes. To recompute everything from scratch, delete `results\mc\*.mat` and
`results\reliability.mat` first. That takes about 4–6 hours on a laptop.

No toolbox is required. The normal and lognormal functions, LHS, KDE and percentiles are implemented in
`core\`. The code also runs in GNU Octave 8 or later, which was used to produce the shipped results.

| Step | Script | Output | Time (2 cores) |
|---|---|---|---|
| FE decks + runs (optional) | `fe/run_fe_mst3.m`, `fe/run_fe_panels.m` | `fe/runs/*.inp`, `*.comm`, `*.mail`, `*.export` | 30–75 min per job |
| FE post | `fe/run_fe_post.m` (CalculiX), `fe/run_fe_post_aster.m` (code_aster) | `results/fe_validation*.mat`, `results/fe_les*.mat` | seconds |
| Verification | `analysis/run_checks.m` | `results/checks.mat` | ~5 min |
| Monte Carlo | `analysis/run_mc.m` | `results/mc/<case>.mat` (176 cases) | ~1.5 min per case |
| Reliability | `analysis/run_reliability.m` | `results/reliability.mat` | ~20 min |
| Extras | `analysis/run_extra.m` | `results/extra.mat` (patch scenarios, collapse sequence) | ~5 min |
| Figures | `viz/make_figures_matlab.m` | `figures/FigM*.{tiff,pdf,png}` | ~5 min |
| Tables | `analysis/export_tables.m` | `results/tables/*.csv` | ~2 min |

### If the Claude MATLAB connector does not start

The connector error `...\R2024b\bin\bin\win64\MATLAB.exe` means its MATLAB-root setting ends in `\bin`.
In the Claude desktop app, set it to `C:\Program Files\MATLAB\R2024b`, which is the folder *above* `bin`.
Then restart the extension. None of the steps above need the connector.

Run only part of the study:

```matlab
>> startup_hg
>> run_mc(struct('filter', @(c) strcmp(c.les,'CSR') && strcmp(c.block,'base')))
>> make_figures_matlab([3 4 5])      % FE validation figures only
```

## 2. Finite-element validation

### Models (`fe/`)

* **MST-3 box girder (Nishihara 1984), pure bending.**
  * Geometry: 1/2 + 1 + 1/2 frame spaces (L = 1080 mm).
  * Frames: transverse frames modelled as DY/DZ ties at x = 270 and 810 mm.
  * End sections: kept plane by rigid links to master nodes (code_aster `LIAISON_SOLIDE`; CalculiX linear MPCs).
  * Loading: equal and opposite end rotations are prescribed, and the moment is taken from the end reactions.
* **Stiffened panels** (FPSO deck, bottom and inner bottom, and the MST-3 deck).
  * Geometry: three stiffeners, 1/2 + 1 + 1/2 bays, with frames as supports.
  * Edges: symmetric unloaded edges (DRX = 0, straight edge).
  * Loading: displacement-controlled end shortening to 2.5 εY.
  * Corrosion: uniform corrosion d = 0, 2 and 4 mm on plate, web and flange.
* **Initial imperfections** (a-priori standard values, not fitted):
  * plate: 0.1β²t (Smith et al. 1988, average level);
  * column: 0.0015a;
  * sideways: 0.0015a.
  * Slight and severe levels are run for MST-3.
* **Welding residual stress:** Faulkner model with η = 3. Tension equal to σY is applied over ηt next to each weld, and the self-balancing compression acts in the plate field. It enters the analysis as an initial stress (code_aster `ETAT_INIT`; CalculiX `*INITIAL CONDITIONS, TYPE=STRESS`).
* **Material:** elastic–perfectly plastic, with σY from the source data.

### Running code_aster

```bash
cd ETH_HullGirder/matlab/fe/runs
run_aster mst3_avg_rs3.export            # code_aster ≥ 15 (older: as_run mst3_avg_rs3.export)
run_aster pan_deck_d20.export            # ... one per deck
```

Then, in MATLAB, run `fe/run_fe_post_aster`. It reads `*_aster_table.txt` (IMPR_TABLE, TABLEAU format),
which contains the moment–rotation history (MST-3) or the force–shortening history (panels). The `.rmed`
files open in ParaVis/Salome for von Mises and deformed-shape plots.

### Running CalculiX

Set `STEP_FE_RUN = true` in `RUN_ALL.m` to rewrite all decks and run `ccx`. On Windows, `ccx` comes, for
example, with PrePoMax or the bConverged CalculiX build, and it must be on the PATH. To run one deck by hand,
type `ccx -i mst3_avg_rs3` in `fe\runs`. Large `.frd` result files are not shipped. The 3-D figures use the
compact caches `results\fe_shape_*.mat`, and all curves come from the shipped `.dat` files.

### How the FE enters the reliability study

`fe/run_fe_post.m` builds the FE load–end-shortening curves as functions of d and stores them in
`results/fe_les.mat`. `core/hg_les_table.m` then calibrates every CSR curve of the matching element group:

  σ_cal(e, d) = σ_CSR(e, d) · σ_FE(e, d_c) / σ_CSR(e, d_c),  d_c = clamp(d, FE range).

Some static CalculiX runs (deck 2 and 4 mm) stopped shortly after the collapse load, because static
Newton iteration cannot follow a sharp snap. Beyond the last converged increment, the curve continues along
the CSR unloading shape of the same panel and corrosion (`fe/hg_fe_csr_tail.m`). The continuation is
entered at the point where the CSR curve has lost the same fraction of its peak, and it is scaled to the
last FE stress.

A run that fails *before* the peak is repeated automatically by `run_fe_panels.m`. The repeat is a
quasi-static implicit dynamic analysis: HHT α = −0.3, with a loading time of 1 s, which is much longer
than the panel's natural periods. This was needed for the inner bottom at 4 mm. Above e = 2.5 the FE/CSR
ratio is held at its last value. The FE-calibrated Monte Carlo cases (`les = 'FE'` in
`analysis/hg_cases.m`) repeat the base study with these curves. Comparing them with the CSR cases shows how
sensitive the conclusions are to the load-shortening model.

## 3. Data provenance and integrity

* **FPSO midship section:** representative and author-defined (Suezmax-size). It is not a specific vessel.
  Owner or SomatrixMarine scantlings and gauging data replace `core/hg_fpso_section.m` and the wastage
  parameters in `analysis/hg_cases.m`.
* **MST-3 data:** the geometry and test collapse moment are as reported by Shi et al. (2023),
  doi:10.3390/jmse11020373.
* **Dow (1991) frigate:** not modelled, because no complete open scantlings are available.
* **Random numbers:** all seeds are fixed (`core/hg_seed.m` derives them from case labels). `core/hg_rng.m`
  uses MATLAB's `RandStream('mt19937ar')` or Octave's Mersenne-twister generator. Each platform repeats
  exactly, but MATLAB and Octave seed the generator differently. The realisations are therefore statistically
  equivalent rather than bit-identical, and Monte Carlo statistics agree within sampling error.

## 4. Results produced (this build)

See `results/tables/*.csv` and `figures/`. The manuscript reads its validation and FE-calibration numbers
from `results/tables/T_validation_MST3.csv`, `T_FE_LES_peaks.csv`, `T_capacities.csv` and
`T_results_25y_{CSR,FE}.csv`. These CSV files
hold every number the manuscript uses (the manuscript sources are not in this repository).
