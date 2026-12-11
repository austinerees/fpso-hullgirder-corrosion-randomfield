function X = hg_load_mc(les, block, basis, level, Lc)
%HG_LOAD_MC  Load one Monte Carlo case result (empty if not computed).
here = fileparts(fileparts(mfilename('fullpath')));
c = struct('les', les, 'block', block, 'basis', basis, 'level', level, 'Lc', Lc);
f = fullfile(here, 'results', 'mc', [hg_case_key(c) '.mat']);
if exist(f, 'file'), X = load(f); else, X = []; end
end
