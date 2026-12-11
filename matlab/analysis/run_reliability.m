function run_reliability()
%RUN_RELIABILITY  Annual reliability for all age-referenced cases (f_env = 1.0 and 0.5; 0.4/0.6 at 25 y)
%  -> results/reliability.mat  (table R with fields les, block, age, Lc, mode, f_env, beta, beta_form, cov)
here = fileparts(fileparts(mfilename('fullpath'))); od = fullfile(here, 'results', 'mc');
S = hg_fpso_section(); RL = hg_rule_loads(S);
fl = dir(fullfile(od, '*_age_*.mat')); R = struct('les', {}, 'block', {}, 'age', {}, 'Lc', {}, 'mode', {}, 'f_env', {}, ...
    'beta', {}, 'beta_form', {}, 'is_cov', {}, 'alpha', {});
rf = fullfile(here, 'results', 'reliability.mat');
if exist(rf, 'file'), Q = load(rf); R = Q.R; end
for k = 1:numel(fl)
    X = load(fullfile(od, fl(k).name)); c = X.c;
    if ~any(strcmp(c.block, {'base', 'pureSpatial', 'dS0.2', 'dS0.6'})), continue; end
    fes = [1.0 0.5]; if strcmp(c.block, 'base') && c.level == 25, fes = [1.0 0.6 0.5 0.4]; end
    for mode = {'sag', 'hog'}
        Mu = double(X.(['Mu_' mode{1}]));
        for fe = fes
            hit = arrayfun(@(r) strcmp(r.les, c.les) && strcmp(r.block, c.block) && r.age == c.level && isequal(r.Lc, c.Lc) ...
                && strcmp(r.mode, mode{1}) && r.f_env == fe, R);
            if any(hit), continue; end
            o = hg_reliability(Mu, RL.(['Msw_' mode{1}]), RL.(['Mw_' mode{1}]), fe);
            R(end+1) = struct('les', c.les, 'block', c.block, 'age', c.level, 'Lc', c.Lc, 'mode', mode{1}, 'f_env', fe, ...
                'beta', o.beta, 'beta_form', o.beta_form, 'is_cov', o.is_cov, 'alpha', o.alpha); %#ok<AGROW>
        end
    end
    fprintf('reliability %s done (%d entries)\n', fl(k).name, numel(R));
    save('-mat', rf, 'R');
end
% deterministic references: intact and CSR net capacity (only model/yield uncertainty on Mu)
T = hg_les_table(S.el); Ref = struct('case', {}, 'mode', {}, 'f_env', {}, 'beta', {});
ff = fullfile(here, 'results', 'fe_les.mat'); Tf = [];
if exist(ff, 'file'), Lq = load(ff); Tf = hg_les_table(S.el, struct('fe', Lq.FEcal)); end
cases = {'intact', 'csr_net'}; if ~isempty(Tf), cases = [cases {'intact_FE', 'csr_net_FE'}]; end
for mode = {'sag', 'hog'}
    for cs = cases
        d = zeros(1, S.N); if ~isempty(strfind(cs{1}, 'csr_net')), d = 0.5 * S.el.tc'; end
        Tu = T; if ~isempty(strfind(cs{1}, '_FE')), Tu = Tf; end
        M = hg_smith(S, d, mode{1}, Tu);
        for fe = [1.0 0.6 0.5 0.4]
            o = hg_reliability(M * (1 + 1e-6 * randn(2000, 1)), RL.(['Msw_' mode{1}]), RL.(['Mw_' mode{1}]), fe);
            Ref(end+1) = struct('case', cs{1}, 'mode', mode{1}, 'f_env', fe, 'beta', o.beta); %#ok<AGROW>
        end
    end
end
save('-mat', rf, 'R', 'Ref');
end
