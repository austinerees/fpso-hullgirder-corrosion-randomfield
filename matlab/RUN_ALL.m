% RUN_ALL  One-command reproduction of the MATLAB/FE part of the ETH_HullGirder study.
%   >> cd <...>\ETH_HullGirder\matlab
%   >> RUN_ALL
%  Every step caches its output in results\ and is skipped/resumed when the cache exists, so RUN_ALL can be
%  re-run after an interruption.  Delete a file in results\ (or results\mc\) to force that step to recompute.
%
%  STEP_FE_RUN = false (default): the shipped FE results (fe\runs\*.dat, *_info.mat) are post-processed.
%  STEP_FE_RUN = true : the FE decks are rewritten and CalculiX ('ccx' on the PATH) is run (~1 h per job).
%  code_aster: run fe\runs\*.export with run_aster / as_run, then set STEP_ASTER_POST = true.
STEP_FE_RUN = false; STEP_FE_POST = true; STEP_ASTER_POST = false;
STEP_CHECKS = true; STEP_MC = true; STEP_REL = true; STEP_EXTRA = true; STEP_FIG = true; STEP_TAB = true;

here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
cd(here); startup_hg(); t0 = tic;
if STEP_FE_RUN
    cd(fullfile(here, 'fe')); run_fe_mst3; run_fe_panels; cd(here);
end
if STEP_FE_POST,    cd(fullfile(here, 'fe')); run_fe_post;       cd(here); end
if STEP_ASTER_POST, cd(fullfile(here, 'fe')); run_fe_post_aster; cd(here); end
if STEP_CHECKS && ~exist(fullfile(here, 'results', 'checks.mat'), 'file'), run_checks(); end
if STEP_MC
    run_mc(struct('filter', @(c) strcmp(c.les, 'CSR')));          % 113 cases (cached in results\mc)
    run_mc(struct('filter', @(c) strcmp(c.les, 'FE')));           %  63 cases with FE-calibrated curves
end
if STEP_REL,   run_reliability(); end
if STEP_EXTRA && ~exist(fullfile(here, 'results', 'extra.mat'), 'file'), run_extra(); end
if STEP_FIG,   make_figures_matlab(); end
if STEP_TAB,   export_tables(); end
fprintf('RUN_ALL finished in %.1f min. Figures in figures, tables in results/tables.\n', toc(t0)/60);
