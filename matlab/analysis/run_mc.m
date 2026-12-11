function run_mc(opts)
%RUN_MC  Monte Carlo study (resumable).  Each case -> results/mc/<key>.mat with Mu samples (sag & hog).
%  opts.n (2000), opts.les ('CSR','FE' or 'both'), opts.filter (function handle on case struct).
if nargin < 1, opts = struct(); end
n = getf(opts, 'n', 2000); here = fileparts(fileparts(mfilename('fullpath')));
od = fullfile(here, 'results', 'mc'); if ~exist(od, 'dir'), mkdir(od); end
S = hg_fpso_section(); Tcsr = hg_les_table(S.el);
Tfe = [];
fefile = fullfile(here, 'results', 'fe_les.mat');
C = hg_cases();
if isfield(opts, 'filter'), C = C(arrayfun(opts.filter, C)); end
for k = 1:numel(C)
    c = C(k); key = hg_case_key(c); f = fullfile(od, [key '.mat']);
    if exist(f, 'file'), continue; end
    if strcmp(c.les, 'FE')
        if isempty(Tfe)
            if ~exist(fefile, 'file'), fprintf('skip %s (no FE LES yet)\n', key); continue; end
            L = load(fefile); Tfe = hg_les_table(S.el, struct('fe', L.FEcal));
        end
        T = Tfe;
    else
        T = Tcsr;
    end
    m = hg_mean_wastage(S, c.basis, c.level);
    t0 = tic;
    [D, info] = hg_wastage(S, m, c.Lc, n, hg_seed(c.block, c.basis, c.level, c.Lc, c.kernel), c.dG, c.dS, struct('kernel', c.kernel));
    Mu_sag = single(hg_smith(S, D, 'sag', T)); Mu_hog = single(hg_smith(S, D, 'hog', T));
    Mu_uni = [hg_smith(S, m', 'sag', T), hg_smith(S, m', 'hog', T)];
    info = rmfield(info, 'G'); %#ok<NASGU>
    save('-mat', f, 'c', 'Mu_sag', 'Mu_hog', 'Mu_uni', 'info');
    fprintf('%-45s %5.0f s  mean %.3f/%.3f GNm  COV %.1f/%.1f %%\n', key, toc(t0), mean(Mu_sag)/1e12, mean(Mu_hog)/1e12, ...
        100*std(Mu_sag)/mean(Mu_sag), 100*std(Mu_hog)/mean(Mu_hog));
end
end
function v = getf(s, f, d), if isfield(s, f), v = s.(f); else, v = d; end, end
