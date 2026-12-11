% RUN_FE_MST3  Nonlinear FE validation of the Smith solver on Nishihara's MST-3 box girder.
%  Model: 1/2 + 1 + 1/2 frame spaces (length 2a = 1080 mm), 4-node shells, elastic-perfectly plastic
%  steel, geometric nonlinearity, rigid end sections rotated in pure bending, frames keep section shape.
%  Imperfections (a-priori 'average' values, not tuned):  plate 0.1*beta^2*t (m = a/s half-waves),
%  column 0.0015a, stiffener sideways 0.0015a.  Writes CalculiX (.inp) AND code_aster (.mail/.comm/.export)
%  decks; runs CalculiX if 'ccx' is on the path.  Results -> ../results/fe_mst3_*.mat
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); out = fullfile(here, 'runs'); if ~exist(out, 'dir'), mkdir(out); end
cases = struct('name', {'avg', 'avg_rs3', 'slight_rs3', 'severe_rs3', 'avg_rs3_fine'}, 'kpl', {0.1, 0.1, 0.025, 0.3, 0.1}, ...
               'eta', {0, 3, 3, 3, 3}, 'e', {20, 20, 20, 20, 12}, 'nw', {4, 4, 4, 4, 5});
if exist('ONLY', 'var'), cases = cases(ONLY); end
for c = 1:numel(cases)
    cs = cases(c);
    [L, P] = hg_section_mst3(cs.e, cs.nw);
    a = P.a; Lseg = 2*a; nxe = round(Lseg / cs.e); nxe = nxe + mod(nxe, 4);   % frames on grid lines
    xg = linspace(0, Lseg, nxe + 1);
    M = hg_fe_extrude(L, xg);
    beta = P.s / P.t * sqrt(P.sy / P.E);
    X = hg_fe_imperfect(M, a, a/2, cs.kpl * beta^2 * P.t, round(a / P.s), 0.0015*a, 0.0015*a);
    o = struct('E', P.E, 'nu', P.nu, 'sy', P.sy, 'Et', 0.0, 'theta', 0.0045, 'z0', P.D/2, 'xf', [a/2 3*a/2], ...
               'inc0', 0.03, 'incmin', 1e-7, 'incmax', 0.03, 'frdfreq', 6);
    if cs.eta > 0, o.rs = hg_fe_residual(M, cs.eta, P.sy); else, o.rs = []; end
    base = fullfile(out, ['mst3_' cs.name]);
    info = hg_fe_write_ccx_bending(M, X, [base '.inp'], o);
    hg_fe_write_aster_bending(M, X, base, o); hg_fe_aster_rs(base, M, o.rs);
    fprintf('MST-3 %s: %d nodes, %d shells, beta = %.2f, w_pl = %.2f mm\n', cs.name, info.nn, info.ne, beta, cs.kpl*beta^2*P.t);
    if system('which ccx > /dev/null 2>&1') == 0 && ~exist('NORUN', 'var')
        cmd = sprintf('cd "%s" && OMP_NUM_THREADS=2 ccx -i %s > %s.log 2>&1', out, ['mst3_' cs.name], ['mst3_' cs.name]);
        t0 = tic; system(cmd); fprintf('  CalculiX finished in %.0f s\n', toc(t0));
    end
    if exist([base '.dat'], 'file') && exist([base '.sta'], 'file')
        T = hg_fe_read_ccx_dat([base '.dat'], X, info.q0, info.q1, o.z0);
        kap = abs(T.th1 - T.th0) / info.L;               % curvature 1/mm
        Mo = abs(T.M1);                                   % N mm
        [Mu, iu] = max(Mo);
        R = struct('case', cs, 'kappa', kap, 'M', Mo, 'Mu', Mu, 'kappa_u', kap(iu), 'err_test', Mu / P.Mu_test - 1, ...
                   'P', P, 'info', info, 'beta', beta, 'T', T);
        save('-mat', fullfile(here, '..', 'results', ['fe_mst3_' cs.name '.mat']), 'R');
        fprintf('  Mu = %.3f e8 N mm  (test 5.88e8: %+.1f %%)\n', Mu/1e8, 100*R.err_test);
    end
end
