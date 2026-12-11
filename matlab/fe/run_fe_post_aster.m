% RUN_FE_POST_ASTER  Post-process code_aster runs (fe/runs/*_aster_table.txt written by IMPR_TABLE).
%  Same outputs as run_fe_post.m (CalculiX twin): ../results/fe_validation_aster.mat and fe_les_aster.mat.
%  Run the decks first, e.g. in a code_aster shell:   cd fe/runs ; run_aster mst3_avg_rs3.export
%  (older installs: as_run mst3_avg_rs3.export). Panel decks: run_aster pan_deck_d20.export, etc.
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); rd = fullfile(here, '..', 'results'); runs = fullfile(here, 'runs');
% ---------------- MST-3 bending ----------------
V = struct('name', {}, 'kappa', {}, 'M', {}, 'Mu', {}, 'kappa_u', {}, 'err_test', {}, 'done', {});
names = {'avg', 'avg_rs3', 'slight_rs3', 'severe_rs3', 'avg_rs3_fine'};
[~, P] = hg_section_mst3(20, 4);
for k = 1:numel(names)
    f = fullfile(runs, ['mst3_' names{k} '_aster_table.txt']);
    if ~exist(f, 'file'), continue; end
    T = hg_aster_read_tableau(f);
    r = strcmp(T.INTITULE, 'MOM_END1'); t = T.INST(r);
    cm = hg_aster_pick(T, {'MOMENT_Y', 'MOMENT_DRY', 'DRY'}); Mo = abs(cm(r));
    rr = strcmp(T.INTITULE, 'ROT') & isfinite(hg_aster_pick(T, {'DRY'}));
    if any(rr)          % two master nodes per instant: rotation difference / span
        tr = T.INST(rr); dr = T.DRY(rr); [tu, ~, j] = unique(tr);
        dth = accumarray(j, dr, [], @(v) max(v) - min(v)); kap = interp1(tu, dth, t) / (2*P.a);
    else
        kap = 2*0.0045*t / (2*P.a);
    end
    [t, o] = sort(t); Mo = Mo(o); kap = kap(o);
    [Mu, iu] = max(Mo);
    V(end+1) = struct('name', names{k}, 'kappa', kap(:)', 'M', Mo(:)', 'Mu', Mu, 'kappa_u', kap(iu), ...
                      'err_test', Mu/P.Mu_test - 1, 'done', t(end) > 0.999); %#ok<SAGROW>
    fprintf('MST-3 code_aster %-14s Mu = %.3f e8 N mm (%+.1f %% vs test)\n', names{k}, Mu/1e8, 100*(Mu/P.Mu_test - 1));
end
% ---------------- panel LES ----------------
PAN = hg_fe_panel_defs(); LES = struct('name', {}, 'd', {}, 'e', {}, 's', {}, 'peak', {});
for ip = 1:numel(PAN)
    Q = PAN(ip); ee = 0:0.02:2.5; Sd = []; dd = []; pk = [];
    for d = Q.dlist
        nm = sprintf('pan_%s_d%02d', Q.name, round(10*d)); base = fullfile(runs, nm);
        f = [base '_aster_table.txt'];
        if ~exist(f, 'file') || ~exist([base '_info.mat'], 'file'), continue; end
        I = load([base '_info.mat']); T = hg_aster_read_tableau(f);
        rF = strcmp(T.INTITULE, 'FX_END1'); rU = strcmp(T.INTITULE, 'UX');
        Fx = hg_aster_pick(T, {'DX'}); [tF, o] = sort(T.INST(rF)); F = Fx(rF); F = F(o);
        U = interp1(T.INST(rU), Fx(rU), tF);
        epsr = abs(U(:)') / I.info.L / (Q.sy / Q.E); sr = abs(F(:)') / I.info.A / Q.sy;
        [epsr, o] = unique([0 epsr]); sr = [0 sr]; sr = sr(o);
        if epsr(end) < 1.5, fprintf('  %s incomplete\n', nm); continue; end
        s = interp1(epsr, sr, ee, 'linear', sr(end)); s(ee > epsr(end)) = sr(end);
        Sd(end+1,:) = s; dd(end+1) = d; pk(end+1) = max(sr); %#ok<SAGROW>
        fprintf('  %s (code_aster): sigma_u/sigma_Y = %.3f\n', nm, max(sr));
    end
    if ~isempty(dd), LES(end+1) = struct('name', Q.name, 'd', dd, 'e', ee, 's', Sd, 'peak', pk); end %#ok<SAGROW>
end
save('-mat', fullfile(rd, 'fe_validation_aster.mat'), 'V');
save('-mat', fullfile(rd, 'fe_les_aster.mat'), 'LES');
fprintf('Compare with the CalculiX twin in results/fe_validation.mat (same mesh, imperfections and residual stress).\n');

