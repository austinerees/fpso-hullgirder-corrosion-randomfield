% RUN_FE_POST  Post-process the FE runs: MST-3 bending validation (all cases found) and FE LES curves.
%  -> ../results/fe_validation.mat, ../results/fe_les.mat (FEcal struct for hg_les_table)
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); rd = fullfile(here, '..', 'results'); runs = fullfile(here, 'runs');
% ---------------- MST-3 bending ----------------
tern = {'', '  [incomplete]'};
V = struct('name', {}, 'kappa', {}, 'M', {}, 'Mu', {}, 'kappa_u', {}, 'err_test', {}, 'done', {});
names = {'avg', 'avg_rs3', 'slight_rs3', 'severe_rs3', 'avg_rs3_fine'};
for k = 1:numel(names)
    base = fullfile(runs, ['mst3_' names{k}]);
    if ~exist([base '.dat'], 'file'), continue; end
    e = 20; nw = 4; if ~isempty(strfind(names{k}, 'fine')), e = 12; nw = 5; end
    [L, P] = hg_section_mst3(e, nw); nxe = round(2*P.a/e); nxe = nxe + mod(nxe, 4);
    M = hg_fe_extrude(L, linspace(0, 2*P.a, nxe + 1)); nn = size(M.X,1);
    T = hg_fe_read_ccx_dat([base '.dat'], M.X, nn + 2, nn + 4, P.D/2);
    if isempty(T.time), continue; end
    kap = abs(T.th1 - T.th0) / (2*P.a); Mo = abs(T.M1);
    [Mu, iu] = max(Mo);
    sta = fileread([base '.sta']); done = ~isempty(regexp(sta, '1\.000000E\+00', 'once')) || T.time(end) > 0.999;
    if ~done && T.time(end) < 0.5, fprintf('MST-3 FE %-14s skipped (run incomplete, t = %.2f)\n', names{k}, T.time(end)); continue; end
    V(end+1) = struct('name', names{k}, 'kappa', kap, 'M', Mo, 'Mu', Mu, 'kappa_u', kap(iu), 'err_test', Mu/P.Mu_test - 1, 'done', done); %#ok<SAGROW>
    fprintf('MST-3 FE %-14s Mu = %.3f e8 N mm (%+.1f %% vs test)%s\n', names{k}, Mu/1e8, 100*(Mu/P.Mu_test - 1), tern{2 - done});
end
% ---------------- panel LES ----------------
PAN = hg_fe_panel_defs(); LES = struct('name', {}, 'd', {}, 'e', {}, 's', {}, 'peak', {}, 'eend', {});
for ip = 1:numel(PAN)
    P = PAN(ip); ee = 0:0.02:2.5; Sd = []; dd = []; pk = []; en = [];
    for d = P.dlist
        nm = sprintf('pan_%s_d%02d', P.name, round(10*d)); base = fullfile(runs, nm);
        if ~exist([base '.dat'], 'file'), continue; end
        I = load([base '_info.mat']);
        T = hg_fe_read_ccx_panel([base '.dat'], I.info.m1);
        if numel(T.u) < 5, continue; end
        epsr = abs(T.u) / I.info.L / (P.sy / P.E); sr = abs(T.F) / I.info.A / P.sy;
        [epsr, o] = unique([0 epsr]); sr = [0 sr]; sr = sr(o);
        [smax, ip] = max(sr); postpeak = epsr(end) > epsr(ip) + 0.03 && sr(end) < 0.97*smax;
        if epsr(end) < 1.5 && ~postpeak, fprintf('  %s incomplete (eps/epsY = %.2f)\n', nm, epsr(end)); continue; end
        if epsr(end) < 1.5, fprintf('  %s ended post-collapse at eps/epsY = %.2f (sigma = %.3f of peak); continued with the CSR unloading shape\n', nm, epsr(end), sr(end)/smax); end
        s = interp1(epsr, sr, ee, 'linear', NaN);
        if epsr(end) < ee(end)          % extend with the CSR unloading shape (see hg_fe_csr_tail)
            jx = ee > epsr(end); s(jx) = hg_fe_csr_tail(P.name, d, epsr(end), sr(end), smax, ee(jx));
        end
        Sd(end+1,:) = s; dd(end+1) = d; pk(end+1) = max(sr); en(numel(dd)) = epsr(end); %#ok<SAGROW>
        fprintf('  %s: sigma_u/sigma_Y = %.3f at eps/epsY = %.2f (run ends at %.2f)\n', nm, smax, epsr(ip), epsr(end));
    end
    if ~isempty(dd), LES(end+1) = struct('name', P.name, 'd', dd, 'e', ee, 's', Sd, 'peak', pk, 'eend', en); end %#ok<SAGROW>
end
% map FE panels to Smith element groups (FE-calibration of the CSR curves)
map = {'deck', {'deck_wing', 'deck_cargo'}; 'bottom', {'bottom'}; 'innerbot', {'innerbot'}; 'mst3', {'*'}};
FEcal = struct('grp', {}, 'd', {}, 'e', {}, 's', {}); FEmst3 = [];
for k = 1:numel(LES)
    r = find(strcmp(map(:,1), LES(k).name));
    for g = map{r,2}
        st = struct('grp', g{1}, 'd', LES(k).d, 'e', LES(k).e, 's', LES(k).s);
        if strcmp(LES(k).name, 'mst3'), FEmst3 = st; else, FEcal(end+1) = st; end %#ok<SAGROW>
    end
end
save('-mat', fullfile(rd, 'fe_validation.mat'), 'V');
if ~isempty(FEcal) && numel(FEcal) == 4 && all(arrayfun(@(f) numel(f.d) >= 2, FEcal))
    save('-mat', fullfile(rd, 'fe_les.mat'), 'FEcal', 'LES', 'FEmst3');
else
    save('-mat', fullfile(rd, 'fe_les_partial.mat'), 'FEcal', 'LES', 'FEmst3');
end

