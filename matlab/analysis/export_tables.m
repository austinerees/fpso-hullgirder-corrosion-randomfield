function export_tables()
%EXPORT_TABLES  Write the result tables of the paper as CSV files into results/tables.
here = fileparts(fileparts(mfilename('fullpath'))); rd = fullfile(here, 'results'); td = fullfile(rd, 'tables');
if ~exist(td, 'dir'), mkdir(td); end
S = hg_fpso_section(); T = hg_les_table(S.el); LCS = [0 0.5 1 2 5 10 Inf];
% --- validation table
if exist(fullfile(rd, 'fe_validation.mat'), 'file')
    V = load(fullfile(rd, 'fe_validation.mat')); V = V.V; Sm = hg_mst3_section(); Tm = hg_les_table(Sm.el);
    fid = fopen(fullfile(td, 'T_validation_MST3.csv'), 'w'); fprintf(fid, 'model,Mu_1e8Nmm,error_vs_test_pct,complete\n');
    for k = 1:numel(V), fprintf(fid, 'FE %s,%.4f,%.2f,%d\n', V(k).name, V(k).Mu/1e8, 100*V(k).err_test, V(k).done); end
    Mc = hg_smith(Sm, [], 'sag', Tm); fprintf(fid, 'Smith CSR curves,%.4f,%.2f,1\n', Mc/1e8, 100*(Mc/5.88e8 - 1));
    Lf = fullfile(rd, 'fe_les.mat'); if ~exist(Lf, 'file'), Lf = fullfile(rd, 'fe_les_partial.mat'); end
    if exist(Lf, 'file'), L = load(Lf); if ~isempty(L.FEmst3)
        Mf = hg_smith(Sm, [], 'sag', hg_les_table(Sm.el, struct('fe', L.FEmst3)));
        fprintf(fid, 'Smith FE panel curves,%.4f,%.2f,1\n', Mf/1e8, 100*(Mf/5.88e8 - 1)); end, end
    fprintf(fid, 'Test (Nishihara),5.8800,0,1\nNLFEM Shi et al. 2023,5.7400,%.2f,1\n', 100*(5.74/5.88 - 1)); fclose(fid);
end
% --- deterministic capacities (GN m): intact and CSR net, with CSR and FE-calibrated curves
fid = fopen(fullfile(td, 'T_capacities.csv'), 'w'); fprintf(fid, 'quantity,value\n');
Tset = {'CSR', T};
if exist(fullfile(rd, 'fe_les.mat'), 'file'), Lq = load(fullfile(rd, 'fe_les.mat')); Tset(2,:) = {'FE', hg_les_table(S.el, struct('fe', Lq.FEcal))}; end
for q = 1:size(Tset, 1)
    for m = {'sag', 'hog'}
        fprintf(fid, 'intact_%s_%s,%.4f\n', Tset{q,1}, m{1}, hg_smith(S, zeros(1, S.N), m{1}, Tset{q,2}) / 1e12);
        fprintf(fid, 'csrnet_%s_%s,%.4f\n', Tset{q,1}, m{1}, hg_smith(S, 0.5*S.el.tc', m{1}, Tset{q,2}) / 1e12);
    end
end
fclose(fid);
% --- 25-year statistics and reliability
R = []; if exist(fullfile(rd, 'reliability.mat'), 'file'), R = load(fullfile(rd, 'reliability.mat')); end
for les = {'CSR', 'FE'}
    fid = fopen(fullfile(td, sprintf('T_results_25y_%s.csv', les{1})), 'w');
    fprintf(fid, 'Lc_m,mean_sag_GNm,cov_sag_pct,p05_over_CSR_sag,beta_sag_GoG,beta_sag_unr,mean_hog_GNm,cov_hog_pct,p05_over_CSR_hog,beta_hog_GoG,beta_hog_unr\n');
    Tl = T;   % CSR net capacity evaluated with the same LES model as the Monte Carlo cases
    if strcmp(les{1}, 'FE'), Lq = load(fullfile(rd, 'fe_les.mat')); Tl = hg_les_table(S.el, struct('fe', Lq.FEcal)); end
    Mc = [hg_smith(S, 0.5*S.el.tc', 'sag', Tl), hg_smith(S, 0.5*S.el.tc', 'hog', Tl)];
    for L = LCS
        X = hg_load_mc(les{1}, 'base', 'age', 25, L); if isempty(X), continue; end
        row = L; md = {'sag', 'hog'};
        for m = 1:2
            x = double(X.(['Mu_' md{m}])); b = [NaN NaN];
            if ~isempty(R)
                for q = 1:2, fe = [0.5 1.0]; i = find(arrayfun(@(r) strcmp(r.les, les{1}) && strcmp(r.block, 'base') && r.age == 25 && isequal(r.Lc, L) && strcmp(r.mode, md{m}) && r.f_env == fe(q), R.R), 1); if ~isempty(i), b(q) = R.R(i).beta; end, end
            end
            row = [row, mean(x)/1e12, 100*std(x)/mean(x), hg_prctile(x, 5)/Mc(m), b]; %#ok<AGROW>
        end
        fprintf(fid, '%g,%.3f,%.2f,%.3f,%.2f,%.2f,%.3f,%.2f,%.3f,%.2f,%.2f\n', row);
    end
    fclose(fid);
end
% --- FE LES peaks
Lf = fullfile(rd, 'fe_les.mat'); if ~exist(Lf, 'file'), Lf = fullfile(rd, 'fe_les_partial.mat'); end
if exist(Lf, 'file')
    L = load(Lf); fid = fopen(fullfile(td, 'T_FE_LES_peaks.csv'), 'w'); fprintf(fid, 'panel,d_mm,sigma_u_over_sigmaY_FE,sigma_u_over_sigmaY_CSR\n');
    grp = struct('deck', 'deck_cargo', 'bottom', 'bottom', 'innerbot', 'innerbot');
    for k = 1:numel(L.LES)
        for q = 1:numel(L.LES(k).d)
            csr = NaN;
            if isfield(grp, L.LES(k).name)
                i = find(strcmp(S.el.grp, grp.(L.LES(k).name)) & S.el.kind == 0, 1); p = hg_elem_props(sub(S.el, i), L.LES(k).d(q));
                f = fieldnames(p); for z = 1:numel(f), p.(f{z}) = repmat(p.(f{z}), 1, numel(T.e)); end
                csr = max(hg_les_csr(T.e, p)) / S.el.sy(i);
            end
            fprintf(fid, '%s,%g,%.4f,%.4f\n', L.LES(k).name, L.LES(k).d(q), L.LES(k).peak(q), csr);
        end
    end
    fclose(fid);
end
fprintf('tables written to %s\n', td);
end
function s = sub(el, i), f = fieldnames(el); s = struct(); for k = 1:numel(f), s.(f{k}) = el.(f{k})(i); end, end
