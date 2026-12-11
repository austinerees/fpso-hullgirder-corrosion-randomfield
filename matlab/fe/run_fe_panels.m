% RUN_FE_PANELS  FE load-end-shortening (LES) curves of stiffened panels, intact and uniformly
%  corroded (thickness reduction d applied to plate, web and flange).  Imperfections from the as-built
%  geometry with a-priori average amplitudes (plate 0.1 beta^2 t, column and sideways 0.0015 a).
%  Writes CalculiX and code_aster decks; runs CalculiX (if available) unless NORUN exists.
%  Output: ../results/fe_les_<panel>.mat  (eps/epsY, sigma/sigmaY for each d)
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here); out = fullfile(here, 'runs'); if ~exist(out, 'dir'), mkdir(out); end
PAN = hg_fe_panel_defs();
if exist('ONLYPAN', 'var'), PAN = PAN(ONLYPAN); end
for ip = 1:numel(PAN)
    P = PAN(ip);
    for d = P.dlist
        Q = P; Q.t = P.t - d; Q.tw = P.tw - d; Q.tf = max(P.tf - d, 0);
        [L, ~] = hg_section_panel(Q, P.e);
        nxe = round(2*P.a / P.e); nxe = nxe + mod(-nxe, 4); xg = linspace(0, 2*P.a, nxe + 1);
        M = hg_fe_extrude(L, xg);
        beta = P.s / P.t * sqrt(P.sy / P.E);
        X = hg_fe_panel_imperfect(M, P, 0.1 * beta^2 * P.t, max(1, round(P.a / P.s)), 0.0015 * P.a, 0.0015 * P.a);
        o = struct('Et', 0, 'delta', 2.5 * P.sy / P.E * 2 * P.a, 'inc0', 0.04, 'incmin', 1e-7, 'incmax', 0.04, 'frd', d == 0, 'frdfreq', 10);
        if P.eta > 0, o.rs = hg_fe_residual(M, P.eta, P.sy); else, o.rs = []; end
        nm = sprintf('pan_%s_d%02d', P.name, round(10*d)); base = fullfile(out, nm);
        info = hg_fe_write_ccx_panel(M, X, [base '.inp'], Q, o);
        hg_fe_write_aster_panel(M, X, base, Q, o); hg_fe_aster_rs(base, M, o.rs);
        save('-mat', [base '_info.mat'], 'info', 'Q', 'P', 'd', 'o');
        fprintf('%s: %d nodes, %d shells, A = %.0f mm2\n', nm, info.nn, info.ne, info.A);
        if ~exist('NORUN', 'var') && system('which ccx > /dev/null 2>&1') == 0
            system(sprintf('cd "%s" && OMP_NUM_THREADS=2 ccx -i %s > %s.log 2>&1', out, nm, nm));
            % if static Newton fails BEFORE the peak (snap-through of a corroded web/plate), rerun as a
            % quasi-static implicit dynamic analysis (HHT, 1 s loading time); a run that stops AFTER the
            % peak is used as is and continued by hg_fe_csr_tail in run_fe_post
            T = hg_fe_read_ccx_panel([base '.dat'], info.m1); sr = abs(T.F);
            if ~isempty(strfind(fileread([base '.log']), 'smaller than minimum')) && sr(end) >= 0.97 * max(sr)
                o.dyn = true; o.inc0 = 0.005; o.incmax = 0.005; o.incmin = 1e-8;
                info = hg_fe_write_ccx_panel(M, X, [base '.inp'], Q, o); save('-mat', [base '_info.mat'], 'info', 'Q', 'P', 'd', 'o');
                system(sprintf('cd "%s" && OMP_NUM_THREADS=2 ccx -i %s > %s.log 2>&1', out, nm, nm));
            end
        end
    end
end
