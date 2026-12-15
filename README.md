# Spatially correlated corrosion and the residual strength and reliability of an ageing FPSO hull girder

Source code, finite-element models, input data and results for:

> Elakpa, A.A.; Morrison, I. *Effect of Spatially Correlated Corrosion Wastage on the Residual Ultimate Strength and Reliability of an Ageing Floating Production, Storage and Offloading Hull Girder.* Pomorstvo – Scientific Journal of Maritime Research (under review).

The repository holds everything needed to recompute every number, table and figure of the paper:

- the Smith progressive-collapse and reliability code in Python;
- an independent MATLAB re-implementation;
- the nonlinear finite-element (FE) models used for validation and calibration, with their solver logs;
- all stored results.

No value in the paper was typed in by hand. Each one is read from the result files listed in Section 5.

---

## 1. What the study does

- **Wastage model.** Corrosion wastage of a generic converted Suezmax tanker-type FPSO midship section (393 Smith elements) is a two-level lognormal random field. A ship-level corrosion-rate factor *G* (COV *δ*G) multiplies a girth-wise spatial factor *S*i (COV *δ*S). *S*i has an exponential correlation with correlation length *L*c, from 0 to ∞.
- **Sampling.** The field is discretised by Karhunen–Loève (KL) expansion (95 % variance) and sampled by Latin hypercube sampling (LHS), with 2 000 realisations per case and fixed seeds.
- **Capacity.** Each realisation is analysed with Smith's method, using the IACS CSR load–end-shortening (LES) curves. This gives the ultimate vertical bending moment *M*u.
- **Reliability.** The annual reliability index *β* comes from a kernel density of the *M*u samples, a Gumbel annual wave moment, and FORM plus importance sampling (2 × 10⁵ samples).
- **Validation.** The Smith solver is checked against the Nishihara MST-3 box-girder test. It is also checked against nonlinear shell FE analyses (CalculiX) of the MST-3 girder and of the FPSO deck, bottom and inner-bottom panels. The FE results are then used to calibrate the CSR curves (Table A.3).

## 2. Repository layout

| Folder / file | Contents |
|---|---|
| `reproduce_everything.py` | One command for all Python steps (full re-computation, or `--cached`) |
| `code/hgrf/` | Core Python package: `fpso.py` (section, scantlings, *t*c, rule loads), `les.py` (CSR LES curves), `smith.py` (Smith solver, Numba-parallel), `rf.py` (two-level random field, KL, LHS), `reliability.py` (limit state, Gumbel wave moment, KDE, FORM, importance sampling, bootstrap), `benchmarks.py` (MST-3 data) |
| `code/` | Main-study scripts: `stage2_checks.py` (verification, MST-3, discretisation, KL, MC convergence), `run_all.py` (all Monte Carlo cases and reliability, including the sensitivity cases), `analyses_extra.py` (patch scenarios, collapse sequences), `robustness_kd.py` and `robustness_kd_sync.py` (effective-width bias, Table A.4), `make_figures.py`, `reproduce_all.py` / `.sh` |
| `code/results/` | Stored results of the main study (JSON, NPZ, NPY, logs) |
| `extended_analyses/code/` | Extended analyses: reproduction check, extended *L*c sweep (15–100 m), 50 000-sample tail check, compilation, figures of the paper |
| `extended_analyses/results/` | Stored results of the extended analyses |
| `extended_analyses/figures/` | Figures 1–6, 8, 9 and B.1 (SVG, PDF, 600 dpi PNG and TIFF) |
| `tools/` | `make_tables.py` (all result tables as CSV), `export_fig_data_sjmr.py` (data file for Figures 7, 10, 11, A.1), `kl_degeneracy.py` (diagnostic, Section 8) |
| `tables/` | CSV tables written by `tools/make_tables.py` |
| `matlab/` | Independent MATLAB R2024b / GNU Octave implementation (`core/`, `analysis/`, `viz/`), the figure script for Figures 7, 10, 11 and A.1–A.4 (`sjmr/`), FE model generators and post-processing (`fe/`), FE input decks and solver output (`fe/runs/`), and MATLAB results (`results/`). Details: `matlab/README_MATLAB.md` |

## 3. Software used

| Software | Version used | Purpose |
|---|---|---|
| Python | 3.13 (3.10–3.13 work) | Main study |
| NumPy / SciPy / Numba / Matplotlib | 2.5.3 / 1.18.1 / 0.68 / 3.11.2 | Arrays, statistics, compiled parallel Smith solver, figures (`code/requirements.txt`) |
| MATLAB | R2024b, no toolboxes | Independent implementation, Table A.3, Figures 7, 10, 11, A.1–A.4 |
| GNU Octave | ≥ 8 | Alternative to MATLAB for the MATLAB code |
| CalculiX (`ccx`) | 2.21, SPOOLES direct solver, run single-threaded (`OMP_NUM_THREADS=1`) | Nonlinear shell FE analyses (all reported FE results) |
| code_aster | ≥ 15 (decks provided, not run) | Equivalent FE decks generated from the same meshes, for readers who use code_aster |

The CalculiX version is printed in each solver log (`matlab/fe/runs/*.log`). On Windows, `ccx` is available, for example, with PrePoMax or the bConverged build. On Linux it is available as the `calculix-ccx` package.

## 4. How to reproduce

### 4.1 Quick check (about 10 minutes)

```bash
pip install -r code/requirements.txt
python reproduce_everything.py --cached
```

This command:

1. recomputes four stored Monte Carlo cases and compares them with the stored samples (`extended_analyses/results/rev1_00_reproduction_check.json`);
2. rebuilds all figures and the figure data from the stored results;
3. writes every result table to `tables/`.

### 4.2 Full re-computation from scratch, including all sensitivity analyses

```bash
python reproduce_everything.py
```

This deletes the stored Monte Carlo results and recomputes them. It covers about 1.8 million Smith analyses: 612 cases × 2 000 realisations, plus 12 tail checks × 50 000 realisations. Run times on a 2-core Linux machine (steps 1–6 measured in a full re-run of this repository; steps 7–8 from the original run logs):

| Step | Script | What it computes | Time (2 cores) |
|---|---|---|---|
| 1 | `code/stage2_checks.py` | Verification and validation (Table 4, A.1, A.2, Figure A.1 data) | 1 min |
| 2 | `code/run_all.py` | All Monte Carlo cases (rule-, gross- and age-referenced wastage, *L*c = 0–10 m and ∞) and reliability. Includes the sensitivity cases: spatial-only model, *δ*S = 0.2 and 0.6, squared-exponential kernel, *f*env = 0.4 / 0.5 / 0.6 / 1.0, bootstrap intervals | 37 min |
| 3 | `code/analyses_extra.py` | Patch scenarios (Figure 11) and collapse sequences (Figure 10) | < 1 min |
| 4 | `code/make_figures.py`, `make_graphical_abstract.py` | Figures of the original submission | < 1 min |
| 5 | `code/robustness_kd.py` (× 2), `code/robustness_kd_sync.py` (× 2) | Effective-width bias study, KD = 1.00 and 0.75; the `_sync` runs use the same seeds and reliability settings as Table 5 (Table A.4) | about 4 min |
| 6 | `extended_analyses/code/rev1_01_extended_sweep.py` | *L*c = 15, 20, 50, 100 m (base and spatial-only models) | 16 min |
| 7 | `extended_analyses/code/rev1_02_tail_verification.py` | 12 × 50 000-sample tail check with bandwidth and parametric-fit variants (Appendix B) | about 20 min |
| 8 | `rev1_03_compile.py`, `rev1_04_figures.py`, `rev1_05_tail_figure.py`, `rev1_fig0*.py` | Compiled results (`rev1_compiled.json`) and Figures 1–6, 8, 9, B.1 | about 2 min |
| 9 | `tools/export_fig_data_sjmr.py`, `tools/make_tables.py` | Figure data for MATLAB; all tables as CSV | < 1 min |
|  | **Total** |  | **about 1 h 20 min** |

Run times scale roughly with 1/(number of cores). Every step caches its results, so an interrupted run resumes where it stopped.

### 4.3 MATLAB (independent implementation, Table A.3, Figures 7, 10, 11 and A.1–A.4)

```matlab
>> cd <repository>/matlab
>> RUN_ALL                            % FE post-processing, reliability, figures, tables (10–20 min with stored MC results)
>> cd analysis; run_tableA4_R2024b    % Table A.3 (CSR vs FE-calibrated LES curves) -> results/tables/T_results_25y_R2024b.csv
>> cd ../sjmr; make_figures_sjmr      % Figures 7, 10, 11, A.1 and A.2-A.4
```

Deleting `matlab/results/mc/*.mat` and `matlab/results/reliability.mat` forces a full MATLAB re-computation, which takes about 4–6 hours. See `matlab/README_MATLAB.md`.

### 4.4 Finite-element analyses (Section 6)

The FE decks are stored ready to run:

```bash
cd matlab/fe/runs
OMP_NUM_THREADS=1 ccx -i mst3_avg_rs3        # one job; repeat for each completed job in Section 6.3
```

Alternatively, set `STEP_FE_RUN = true` in `matlab/RUN_ALL.m`. This rewrites all decks from the model generators and runs them. Then run `matlab/fe/run_fe_post.m` to rebuild the FE results and the calibrated LES curves.

## 5. Where each figure and table comes from

| Item | Script | Result file(s) |
|---|---|---|
| Figure 1 (workflow) | `extended_analyses/code/rev1_fig01_workflow.py` | – |
| Figure 2 (section, discretisation) | `extended_analyses/code/rev1_fig02_midship_drawing.py` | `code/hgrf/fpso.py` |
| Figures 3 and 4 | `extended_analyses/code/rev1_fig03_04.py` | `code/results/extra.json` |
| Figures 5, 6, 8, 9 | `extended_analyses/code/rev1_04_figures.py` | `extended_analyses/results/rev1_compiled.json` |
| Figures 7, 10, 11, A.1 | `matlab/sjmr/make_figures_sjmr.m` (Python twin: `code/make_figures.py`) | `matlab/sjmr/fig_data_sjmr.mat` ← `tools/export_fig_data_sjmr.py` ← `code/results/*` |
| Figures A.2, A.3, A.4 | `matlab/viz/make_figures_matlab.m` (FigM03, FigM04, FigM05) | `matlab/results/fe_*.mat` ← `matlab/fe/runs/*.dat` |
| Figure B.1 | `extended_analyses/code/rev1_05_tail_figure.py` | `extended_analyses/results/tail_verification.json` |
| Tables 1 and 2 (inputs) | – | `code/hgrf/fpso.py`, `matlab/core/hg_fpso_section.m` |
| Table 3 (inputs) | – | `code/hgrf/reliability.py`, `code/run_all.py` (CFG) |
| Table 4, Table A.2 | `tools/make_tables.py` | `code/results/stage2_checks.json`, `matlab/results/tables/T_validation_MST3.csv` |
| Table 5, Table A.1 | `tools/make_tables.py` | `extended_analyses/results/rev1_compiled.json`, `code/results/stage2_checks.json` |
| Table A.3 | `matlab/analysis/run_tableA4_R2024b.m` | `matlab/results/tables/T_results_25y_R2024b.csv` |
| Table A.4 | `tools/make_tables.py` | `code/results/robust_kd1.00_sync.json`, `code/results/robust_kd0.75_sync.json` |
| Table B.1 | `tools/make_tables.py` | `extended_analyses/results/tail_verification.json` |
| *L*c\*, ages at which *β* < 3.09, data of the Figure 9 map | `tools/make_tables.py` → `tables/key_numbers.csv`, `tables/Fig9_map_data.json` | `extended_analyses/results/rev1_compiled.json` |

## 6. Finite-element models: software, models and how they were used

All reported FE results were computed with **CalculiX 2.21**, using an implicit Newton–Raphson analysis, the SPOOLES direct solver and one thread.

The input decks are written by MATLAB generators in `matlab/fe/`:

- `hg_fe_write_ccx_bending.m` (box girder);
- `hg_fe_write_ccx_panel.m` (panels);
- `hg_fe_imperfect.m` and `hg_fe_panel_imperfect.m` (imperfections);
- `hg_fe_residual.m` (residual stress).

The same generators also write equivalent code_aster decks (`.comm`, `.mail`, `.export`) from the same meshes. These use COQUE_3D shells, GROT_GDEP large rotations, VMIS_ISOT_LINE plasticity, STAT_NON_LINE and the MUMPS solver. They are provided for code_aster users but were **not** used for the reported results.

### 6.1 MST-3 box girder (validation; Figures A.1–A.3, Table 4)

- **Geometry**, from Shi et al. (2023), doi:10.3390/jmse11020373:
  - 720 mm × 720 mm section with 3.05 mm plates;
  - 50 mm × 3.05 mm flat-bar stiffeners at 180 mm;
  - frame span *a* = 540 mm;
  - *σ*Y = 278 MPa, *E* = 206 GPa, *ν* = 0.3.
  - Measured collapse moment: 5.88 × 10⁸ N mm.
- **Model extent:** ½ + 1 + ½ frame spaces (1 080 mm). Transverse frames at x = 270 and 810 mm are modelled as ties on the transverse displacements (DY, DZ).
- **Mesh:** four-node shell elements (CalculiX `S4`) of 20 mm, with four elements over the stiffener height: 10 752 elements and 10 948 nodes.
- **Material:** elastic–perfectly plastic (von Mises), with geometric nonlinearity (`*STEP, NLGEOM`).
- **Boundary conditions and loading:**
  - Each end section is kept plane by linear multipoint constraints (`*EQUATION`) tied to a master node.
  - Equal and opposite end rotations of 0.0045 rad are applied, in step increments of 0.03 (minimum 10⁻⁷).
  - The bending moment is taken from the end reactions, so the girder is in pure bending.
- **Initial imperfections:** applied to the node coordinates at a priori standard levels, not fitted to the test:
  - plate 0.1*λ*p²*t* (Smith et al., average level);
  - column and sideways 0.0015*a*.
  - Sensitivity cases: slight (0.025*λ*p²*t*) and severe (0.3*λ*p²*t*) plate imperfections.
- **Welding residual stress:** Faulkner model, with tension blocks of width 3*t* at *σ*Y next to each weld and balancing compression in the plate field. It enters as an initial stress (`*INITIAL CONDITIONS, TYPE=STRESS`).
- **Use:** checks the Smith solver and the CSR curves against the test and the shell model. *M*u errors against the test:
  - Smith with CSR curves: +11.3 %;
  - shell model (average imperfections + residual stress): −3.1 %;
  - Smith with FE-calibrated curves: −5.8 %.

### 6.2 Stiffened panels of the study ship (LES calibration; Figure A.4, Table A.3)

- **Panels:** deck, bottom and inner bottom of the FPSO section, plus the MST-3 deck panel.
  - Each has three stiffeners and ½ + 1 + ½ bays.
  - Span 4 800 mm (MST-3: 540 mm).
  - Gross scantlings of Table 1 (`matlab/fe/hg_fe_panel_defs.m`).
- **Mesh:** `S4` shells of 100 mm (MST-3 panel: 15 mm), about 4 400–4 700 elements per panel.
- **Material, imperfections and residual stress:** same models as in 6.1, with residual-stress block width factor *η* = 3.
- **Boundary conditions:** unloaded edges kept straight with symmetry (DRX = 0) through `*EQUATION` constraints; the transverse frames act as supports.
- **Loading:** displacement-controlled end shortening to 2.5 *ε*Y, in step increments of 0.04 (minimum 10⁻⁷).
- **Corrosion:** uniform thickness reduction *d* of plate, web and flange:
  - deck: 0, 2 and 4 mm;
  - bottom and inner bottom: 0 and 4 mm.
- **Calibration:**
  - `matlab/fe/run_fe_post.m` stores the FE stress–strain curves in `matlab/results/fe_les.mat`.
  - `matlab/core/hg_les_table.m` then scales every CSR curve of the matching element group by the FE/CSR stress ratio at equal strain. The ratio is interpolated in *d* and held constant outside the analysed range.
  - The MATLAB Monte Carlo cases with `les = 'FE'` repeat the base study with these curves (Table A.3).
- **Runs that needed special treatment:**
  - The 2 mm and 4 mm deck runs stopped soon after the peak load. Their curves are continued from the last converged FE stress with the CSR unloading shape of the same panel (`matlab/fe/hg_fe_csr_tail.m`).
  - The static 4 mm inner-bottom run failed before the peak (`pan_innerbot_d40_try1`). It was repeated as a quasi-static implicit dynamic analysis (`*DYNAMIC`, HHT *α* = −0.3, loading time 1 s, much longer than the panel's natural periods).

### 6.3 FE jobs in `matlab/fe/runs/` and their status

| Job | Model | Status | CalculiX run time (1 thread) |
|---|---|---|---|
| `mst3_avg` | MST-3, average imperfections, no residual stress | completed | 15 min |
| `mst3_avg_rs3` | MST-3, average imperfections + residual stress (reference) | completed | 32 min |
| `mst3_slight_rs3`, `mst3_severe_rs3` | MST-3, imperfection sensitivity | completed | 13 min, 19 min |
| `pan_mst3_d00` | MST-3 deck panel | completed | 4 min |
| `pan_deck_d00` | FPSO deck panel, intact | completed | 25 min |
| `pan_deck_d20`, `pan_deck_d40` | deck panel, 2 and 4 mm | stopped after the peak; continued with the CSR unloading shape | – |
| `pan_bottom_d00`, `pan_bottom_d40` | bottom panel, 0 and 4 mm | completed | 14 min, 20 min |
| `pan_innerbot_d00`, `pan_innerbot_d40` | inner-bottom panel, 0 and 4 mm (4 mm: dynamic) | completed | 10 min, 38 min |
| `mst3_avg_rs3_fine`, `pan_bottom_d20`, `pan_innerbot_d20` | finer MST-3 mesh (12 mm); 2 mm bottom and inner-bottom panels | generated but **not run**; not used in the paper | – |

Each job folder entry has:

- its input deck (`.inp`);
- the solver log (`.log`) and increment summary (`.sta`);
- the printed results (`.dat`), which the post-processing reads;
- the code_aster equivalents.

The large `.frd` result files are not stored; the 3-D plots use the compact caches `matlab/results/fe_shape_*.mat`. The `queue*.sh` files are the helper scripts that ran the jobs one after another.

## 7. Inputs that users may replace

- The midship scantlings (`code/hgrf/fpso.py`, `matlab/core/hg_fpso_section.m`) are author-defined for a generic hull.
- The wastage statistics (`delta_G`, `delta_S`), the linear age model and the Gulf of Guinea wave-load factor `f_env` are literature-based inputs (`code/run_all.py`, CFG).
- Statistics fitted to operator thickness-gauging data can replace any of these.

## 8. Expected small differences on another computer

- **Random numbers.** All seeds are fixed. In a full re-computation on a different computer (Linux, 2 cores), the 168 base cases were bit-identical at *L*c = 0, 5, 10 m and ∞. At *L*c = 0.5, 1 and 2 m the mean *M*u differed by at most 0.015 % and the COV by at most 0.06 percentage points. The reason is that the KL basis has nearly repeated eigenvalues at these correlation lengths. Their eigenvectors are not unique, so the retained basis depends on the linear-algebra library (LAPACK build) used by NumPy. The same effect changes the individual example fields drawn in Figure 3, but not their statistics. `tools/kl_degeneracy.py` shows the eigenvalue gaps.
- **Importance sampling.** The *β* values from importance sampling carry a sampling COV of *P*f below 5.5 %. The bootstrap intervals are given in Table 5.
- **MATLAB and Octave.** These seed their random generators differently from NumPy. Their results agree with the Python results statistically, not sample by sample (see the note to Table A.3).

## 9. Licence and citation

Source code: MIT licence (`LICENSE`). Data, models and figures: CC BY 4.0. Please cite the paper (`CITATION.cff`).

Contact: Augustine Ada Elakpa, Department of Marine and Offshore Engineering, Rivers State University, Port Harcourt, Nigeria. Email: augustine.elakpa@ust.edu.ng. ORCID: 0009-0006-3432-4443.
