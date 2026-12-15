% RUN_TABLEA4_R2024B  Table A.4 of the SJMR manuscript computed natively in MATLAB R2024b:
%  25-year base cases (two-level field, delta_G = 0.3, delta_S = 0.4, exponential kernel, 2000 LHS
%  realisations, seeds from hg_seed('base','age',25,Lc,'exp')), Smith method with the CSR curves and with
%  the finite-element-calibrated curves (results/fe_les.mat).  The CSR and FE columns use the SAME wastage
%  realisations (common random numbers).  beta: KDE capacity + FORM (iHL-RF) + importance sampling (2e5),
%  Gulf of Guinea loading f_env = 0.5.
%  Output: results/tables/T_results_25y_R2024b.csv
here = fileparts(fileparts(mfilename('fullpath')));
cd(here); startup_hg(); t0 = tic;
fprintf('%s\n', version);
S = hg_fpso_section(); RL = hg_rule_loads(S);
Tc = hg_les_table(S.el);
L = load(fullfile(here, 'results', 'fe_les.mat')); Tf = hg_les_table(S.el, struct('fe', L.FEcal));
TT = {'CSR', Tc; 'FE', Tf};
m = hg_mean_wastage(S, 'age', 25);
LCs = [0 2 10 Inf]; md = {'sag', 'hog'};
fid = fopen(fullfile(here, 'results', 'tables', 'T_results_25y_R2024b.csv'), 'w');
fprintf(fid, 'les,mode,Lc_m,mean_GNm,cov_pct,p05_over_CSR,beta_GoG,beta_form_GoG,is_cov\n');
for j = 1:numel(LCs)
    Lc = LCs(j);
    D = hg_wastage(S, m, Lc, 2000, hg_seed('base', 'age', 25, Lc, 'exp'), 0.3, 0.4, struct('kernel', 'exp'));
    for t = 1:2
        for k = 1:2
            Mu = hg_smith(S, D, md{k}, TT{t,2});
            Mc = hg_smith(S, 0.5 * S.el.tc', md{k}, TT{t,2});
            o = hg_reliability(Mu, RL.(['Msw_' md{k}]), RL.(['Mw_' md{k}]), 0.5);
            fprintf(fid, '%s,%s,%g,%.4f,%.3f,%.4f,%.4f,%.4f,%.4f\n', TT{t,1}, md{k}, Lc, mean(Mu)/1e12, ...
                100*std(Mu)/mean(Mu), hg_prctile(Mu, 5)/Mc, o.beta, o.beta_form, o.is_cov);
            fprintf('%s %s Lc=%g mean %.3f cov %.2f p05 %.3f beta %.3f (%.0f s)\n', TT{t,1}, md{k}, Lc, mean(Mu)/1e12, ...
                100*std(Mu)/mean(Mu), hg_prctile(Mu, 5)/Mc, o.beta, toc(t0));
        end
    end
end
fclose(fid);
fprintf('done in %.1f min\n', toc(t0)/60);
