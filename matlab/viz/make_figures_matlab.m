function make_figures_matlab(which)
%MAKE_FIGURES_MATLAB  All 2-D and 3-D figures of the study (MATLAB / GNU Octave), from results/*.mat
%  and the FE runs.  make_figures_matlab() draws everything; make_figures_matlab([3 4]) selected ones.
if nargin < 1, which = 1:16; end
here = fileparts(fileparts(mfilename('fullpath'))); rd = fullfile(here, 'results');
S = hg_fpso_section(); el = S.el; Tcsr = []; Tfe = [];
LCS = [0 0.5 1 2 5 10 Inf]; LX = [0.2 0.5 1 2 5 10 40]; LL = {'0', '0.5', '1', '2', '5', '10', '\infty'};
col = [0.106 0.310 0.447; 0.180 0.525 0.757; 0.522 0.757 0.914; 0.902 0.494 0.133; 0.753 0.224 0.169];
for kfig = which
    try
        switch kfig
            case 1, f01(); case 2, f02(); case 3, f03(); case 4, f04(); case 5, f05(); case 7, f07();
            case 8, f08(); case 9, f09(); case 10, f10(); case 11, f11(); case 12, f12(); case 13, f13();
            case 14, f14(); case 15, f15(); case 16, f16(); otherwise, continue
        end
        fprintf('figure %d done\n', kfig);
    catch err
        fprintf('figure %d skipped: %s\n', kfig, err.message);
    end
end

    function setLc(ax)
        set(ax, 'XScale', 'log', 'XTick', LX, 'XTickLabel', LL, 'XLim', [0.15 55]); xlabel(ax, 'Correlation length L_c (m)');
    end
    function X = mc(les, block, basis, level, Lc)
        X = hg_load_mc(les, block, basis, level, Lc);
        if isempty(X), error('missing MC case %s %s %s %g %g', les, block, basis, level, Lc); end
    end
    function Tb = csrT()
        if isempty(Tcsr), Tcsr = hg_les_table(el); end
        Tb = Tcsr;
    end
    function Tb = feT()
        if isempty(Tfe), Lq = load(fullfile(rd, 'fe_les.mat')); Tfe = hg_les_table(el, struct('fe', Lq.FEcal)); end
        Tb = Tfe;
    end

% ------------------------------------------------------------------ 1: section (2-D + 3-D)
    function f01()
        f = hg_fig(17.5, 9.0);
        ax = axes('Parent', f, 'Position', [0.07 0.40 0.40 0.50]); hold(ax, 'on');
        tags = {'deck', 'bottom', 'innerbottom', 'side', 'innerside', 'clbhd', 'girder', 'stringer', 'bilge', 'corner'};
        names = {'Deck', 'Bottom', 'Inner bottom', 'Side shell', 'Inner side', 'CL bulkhead', 'Girders', 'Stringers', 'Bilge', 'Hard corners'};
        cm = lines(10); mk = {'.', '.', '.', '.', '.', '.', 's', 'd', 'o', 's'}; ms = [6 6 6 6 6 6 3 3 3 4];
        hl = zeros(1, numel(tags));
        for k = 1:numel(tags)
            i = strcmp(el.tag, tags{k});
            hl(k) = plot(ax, el.y(i)/1e3, el.z(i)/1e3, mk{k}, 'Color', cm(k, :), 'MarkerFaceColor', cm(k, :), 'MarkerSize', ms(k), 'LineStyle', 'none');
        end
        axis(ax, 'equal'); xlabel(ax, 'y (m)'); ylabel(ax, 'z (m)'); xlim(ax, [-26 26]); ylim(ax, [-1.5 26]);
        set(ax, 'XTick', -25:5:25, 'YTick', 0:5:25);
        lg = legend(hl, names, 'Box', 'off', 'Color', 'none', 'FontSize', 7, 'Orientation', 'horizontal');
        try, set(lg, 'NumColumns', 3); catch, end
        set(lg, 'Units', 'normalized', 'Position', [0.02 0.02 0.50 0.20]);
        hg_panel_label(ax, sprintf('(A) Smith elements (%d)', S.N));
        ax = axes('Parent', f, 'Position', [0.55 0.10 0.42 0.80]);
        grp = zeros(S.N, 1); for k = 1:numel(tags), grp(strcmp(el.tag, tags{k})) = k; end
        hg_extrude_patch(ax, S, grp, 14.4); colormap(ax, cm); caxis(ax, [0.5 10.5]);
        axis(ax, 'tight'); view(ax, [-52 20]); grid(ax, 'on');
        set(ax, 'XTick', [0 4.8 9.6 14.4], 'YTick', [-24 0 24], 'ZTick', [0 12 24], 'FontSize', 8);
        light(ax, 'Position', [-20 -40 40]); lighting(ax, 'gouraud'); material(ax, 'dull');
        hg_panel_label(ax, '(B) Three frame spaces (3 \times 4.8 m)');
        hg_savefig(f, 'FigM01_section_2D3D');
    end

% ------------------------------------------------------------------ 2: corrosion fields (3-D)
    function f02()
        f = hg_fig(17.5, 7.4); Lcs = [0.5 2 10]; cmap = flipud(hot(64)); cmap = cmap(4:end, :);
        for k = 1:3
            [D, ~] = hg_wastage(S, el.tc, Lcs(k), 1, 99, 0.0, 0.4);
            ax = axes('Parent', f, 'Position', [0.05 + 0.295*(k-1) 0.11 0.26 0.78]);
            hg_extrude_patch(ax, S, D(:) ./ el.tc, 4.8, [0.3 2.0]);
            colormap(ax, cmap); view(ax, [-35 22]);
            set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [0 4.8], 'YLim', [-25.5 25.5], 'ZLim', [-0.5 24.5], 'Box', 'off', ...
                'FontSize', 7, 'XTick', [0 4.8], 'YTick', [-24 0 24], 'ZTick', [0 12 24]);
            hg_panel_label(ax, sprintf('(%c) L_c = %g m', 'A' + k - 1, Lcs(k)));
        end
        cb = colorbar(ax); set(cb, 'Position', [0.925 0.20 0.015 0.60]); ylabel(cb, 'd_i / d_{m,i}', 'FontSize', 8);
        hg_savefig(f, 'FigM02_corrosion_fields_3D');
    end

% ------------------------------------------------------------------ 3: FE validation MST-3
    function f03()
        V = load(fullfile(rd, 'fe_validation.mat')); V = V.V;
        Sm = hg_mst3_section(); Tc = hg_les_table(Sm.el);
        [Mc, ~, Cc] = hg_smith(Sm, [], 'sag', Tc, struct('curve', true, 'nstep', 150, 'dk', 0.02));
        f = hg_fig(17.5, 7.2); ax = axes('Parent', f, 'Position', [0.08 0.15 0.38 0.74]); hold(ax, 'on');
        st = {'-', '-', '--', ':', '-.'}; cc = [0.4 0.4 0.4; 0 0 0; 0.2 0.4 0.8; 0.8 0.3 0.1; 0.3 0.6 0.3];
        leg = {}; nmap = {'avg', 'FE, avg. imperf.'; 'avg_rs3', 'FE, avg. imperf. + RS'; 'slight_rs3', 'FE, slight imperf. + RS'; ...
                          'severe_rs3', 'FE, severe imperf. + RS'; 'avg_rs3_fine', 'FE, avg. + RS, fine mesh'};
        lab = @(n) nmap{strcmp(nmap(:,1), n), 2};
        for k = 1:numel(V)
            plot(ax, V(k).kappa * 1e6, V(k).M / 1e8, st{min(k,5)}, 'Color', cc(min(k,5), :));
            leg{end+1} = lab(V(k).name); %#ok<AGROW>
        end
        plot(ax, Cc.k * 1e6, Cc.M / 1e8, '-', 'Color', [0.6 0.1 0.6], 'LineWidth', 0.8); leg{end+1} = 'Smith, CSR curves';
        Lf = fullfile(rd, 'fe_les.mat'); if ~exist(Lf, 'file'), Lf = fullfile(rd, 'fe_les_partial.mat'); end
        if exist(Lf, 'file')
            L = load(Lf);
            if ~isempty(L.FEmst3)
                Tf = hg_les_table(Sm.el, struct('fe', L.FEmst3));
                [Mf, ~, Cf] = hg_smith(Sm, [], 'sag', Tf, struct('curve', true, 'nstep', 150, 'dk', 0.02));
                plot(ax, Cf.k * 1e6, Cf.M / 1e8, '-', 'Color', [0.9 0.6 0.0]); leg{end+1} = 'Smith, FE panel curves';
            end
        end
        plot(ax, [0 12], [5.88 5.88], 'r--', 'LineWidth', 0.8); leg{end+1} = 'Test (Nishihara MST-3)';
        xlabel(ax, 'Curvature (10^{-6} 1/mm)'); ylabel(ax, 'Bending moment (10^8 N mm)'); xlim(ax, [0 9]); ylim(ax, [0 7]);
        legend(ax, leg, 'Location', 'southeast', 'FontSize', 6.5, 'Box', 'off', 'Color', 'none'); hg_panel_label(ax, '(A) Moment–curvature');
        ax = axes('Parent', f, 'Position', [0.69 0.15 0.29 0.74]); hold(ax, 'on');
        names = [cellfun(lab, {V.name}, 'UniformOutput', false), {'Smith, CSR curves'}]; vals = [[V.Mu] / 5.88e8 - 1, Mc / 5.88e8 - 1];
        if exist('Mf', 'var'), names{end+1} = 'Smith, FE panel curves'; vals(end+1) = Mf / 5.88e8 - 1; end
        nb = numel(names);
        patch(ax, [-5 5 5 -5], [0.4 0.4 nb + 0.6 nb + 0.6], [0.85 0.95 0.85], 'EdgeColor', 'none');
        bh = barh(ax, 1:nb, 100 * vals, 0.6); set(bh, 'FaceColor', [0.45 0.58 0.78], 'EdgeColor', 'none');
        set(ax, 'YTick', 1:nb, 'YTickLabel', names, 'FontSize', 7.5, 'YLim', [0.4 nb + 0.6], 'Layer', 'top');
        xlabel(ax, 'M_u error vs test (%)'); xlim(ax, [-17 17]); set(ax, 'XGrid', 'on');
        for k = 1:numel(vals), text(ax, 100 * vals(k) + sign(vals(k)) * 0.6, k, sprintf('%+.1f', 100 * vals(k)), 'FontSize', 7, 'HorizontalAlignment', ifelse(vals(k) > 0, 'left', 'right')); end
        hg_panel_label(ax, '(B) Validation error (band: ±5 %)');
        hg_savefig(f, 'FigM03_FE_validation_MST3');
    end

% ------------------------------------------------------------------ 4: FE 3-D deformed shape MST-3
    function f04()
        Fr = hg_fe_shape('mst3_avg_rs3');
        [~, ia] = ismember(Fr.U(:, 1), Fr.nodes); U = zeros(size(Fr.X)); U(ia, :) = Fr.U(:, 2:4);
        sc = 10; Xd = Fr.X + sc * U;
        if ~isempty(Fr.PEEQ), [~, ib] = ismember(Fr.PEEQ(:, 1), Fr.nodes); c = zeros(size(Fr.X, 1), 1); c(ib) = Fr.PEEQ(:, 2); lab = 'Equivalent plastic strain';
        else, c = sqrt(sum(U.^2, 2)); lab = '|u| (mm)'; end
        [~, q] = ismember(Fr.elem(:, 2:5), Fr.nodes);
        f = hg_fig(17.5, 9); ax = axes(f);
        patch(ax, 'Faces', q, 'Vertices', Xd, 'FaceVertexCData', c, 'FaceColor', 'interp', 'EdgeColor', 'none');
        axis(ax, 'equal'); view(ax, [-35 25]); colormap(ax, hg_cmap(64)); cb = colorbar(ax); ylabel(cb, lab);
        xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)'); zlabel(ax, 'z (mm)'); light(ax, 'Position', [-1 -1 2], 'Style', 'infinite'); lighting(ax, 'gouraud'); material(ax, 'dull');
        title(ax, sprintf('MST-3 box girder, nonlinear FE at end of loading (displacements x%d)', sc), 'FontWeight', 'normal');
        hg_savefig(f, 'FigM04_FE_MST3_3D');
    end

% ------------------------------------------------------------------ 5: FE panel LES vs CSR (+3-D)
    function f05()
        Lf = fullfile(rd, 'fe_les.mat'); if ~exist(Lf, 'file'), Lf = fullfile(rd, 'fe_les_partial.mat'); end
        L = load(Lf); PAN = hg_fe_panel_defs(); f = hg_fig(17.5, 12);
        Tc = csrT(); names = {'deck', 'bottom', 'innerbot', 'mst3'}; titles = {'Deck', 'Bottom', 'Inner bottom', 'MST-3 panel'};
        grpmap = {'deck_cargo', 'bottom', 'innerbot', ''};
        for k = 1:4
            ax = subplot(2, 2, k); hold(ax, 'on');
            j = find(strcmp({L.LES.name}, names{k})); if isempty(j), axis(ax, 'off'); continue; end
            Lk = L.LES(j); cc = hg_cmap(numel(Lk.d) + 1);
            hq = zeros(1, numel(Lk.d));
            for q = 1:numel(Lk.d)
                ee_ = Lk.eend(q); in = Lk.e <= ee_ + 1e-9;
                hq(q) = plot(ax, Lk.e(in), Lk.s(q, in), '-', 'Color', cc(q, :), 'LineWidth', 1.3);
                if ee_ < Lk.e(end) - 0.01, plot(ax, Lk.e(~in), Lk.s(q, ~in), ':', 'Color', cc(q, :), 'LineWidth', 1.1); end
                if ee_ < Lk.e(end) - 0.01, plot(ax, ee_, interp1(Lk.e, Lk.s(q, :), ee_), 'o', 'Color', cc(q, :), 'MarkerSize', 3); end
            end
            hc = [];
            if k < 4
                i = find(strcmp(el.grp, grpmap{k}) & el.kind == 0, 1);
                for q = 1:numel(Lk.d)
                    r = Lk.d(q) / el.tp(i) / Tc.dr; k0 = floor(r); w = r - k0;
                    cs = (1 - w) * squeeze(Tc.S(i, k0+1, :)) + w * squeeze(Tc.S(i, k0+2, :));
                    h_ = plot(ax, Tc.e, cs, '--', 'Color', cc(q, :), 'LineWidth', 0.8); if isempty(hc), hc = h_; end
                end
            else
                Sm = hg_mst3_section(); Tm = hg_les_table(Sm.el); hc = plot(ax, Tm.e, squeeze(Tm.S(1, 1, :)), '--k', 'LineWidth', 0.8);
            end
            xlim(ax, [0 2.5]); ylim(ax, [0 1.45]); set(ax, 'YTick', 0:0.2:1.2); xlabel(ax, '\epsilon/\epsilon_Y'); ylabel(ax, '\sigma/\sigma_Y');
            lg = arrayfun(@(d) sprintf('FE, d = %.0f mm', d), Lk.d, 'UniformOutput', false);
            lgh = legend(ax, [hq hc], [lg, {'CSR (same d, dashed)'}], 'Location', 'north', 'FontSize', 6.5, 'Box', 'off', 'Color', 'none', 'NumColumns', 2);
            try, set(lgh, 'ItemTokenSize', [12 18]); catch, end
            hg_panel_label(ax, sprintf('(%c) %s', 'A' + k - 1, titles{k}));
        end
        hg_savefig(f, 'FigM05_FE_LES_vs_CSR');
        % 3-D collapse mode of the deck panel
        Fr = [];
        try, Fr = hg_fe_shape('pan_deck_d00'); catch, end
        if ~isempty(Fr)
            [~, ia] = ismember(Fr.U(:, 1), Fr.nodes); U = zeros(size(Fr.X)); U(ia, :) = Fr.U(:, 2:4);
            [~, q] = ismember(Fr.elem(:, 2:5), Fr.nodes); Xd = Fr.X + 5 * [0*U(:,1) U(:,2:3)];
            c = U(:, 3); f = hg_fig(17.5, 7.5); ax = axes('Parent', f, 'Position', [0.06 0.10 0.74 0.78]);
            patch(ax, 'Faces', q, 'Vertices', Xd / 1e3, 'FaceVertexCData', c, 'FaceColor', 'interp', 'EdgeColor', 'none');
            axis(ax, 'equal'); view(ax, [-25 35]); cm = max(abs(c)); colormap(ax, hg_cmap(64, 'div')); caxis(ax, [-cm cm]); cb = colorbar(ax); ylabel(cb, 'u_z (mm)');
            xlabel(ax, 'x (m)'); ylabel(ax, 'y (m)'); zlabel(ax, 'z (m)'); light(ax, 'Position', [-1 -1 2], 'Style', 'infinite'); lighting(ax, 'gouraud'); material(ax, 'dull');
            title(ax, 'Deck stiffened panel (1/2+1+1/2 bays), FE collapse mode (lateral displacements x5)', 'FontWeight', 'normal');
            hg_savefig(f, 'FigM06_FE_deck_panel_3D');
        end
    end

% ------------------------------------------------------------------ 7: moment-curvature FPSO
    function f07()
        f = hg_fig(17.5, 7); T = csrT(); Lf = fullfile(rd, 'fe_les.mat'); hasFE = exist(Lf, 'file');
        if hasFE, L = load(Lf); Tf = hg_les_table(el, struct('fe', L.FEcal)); end
        E = load(fullfile(rd, 'extra.mat'));
        for k = 1:2
            md = {'hog', 'sag'}; ax = subplot(1, 2, k); hold(ax, 'on');
            ds = {zeros(1, S.N), 0.5 * el.tc', el.tc', E.Q.(md{k}).worst.d};
            lab = {'Intact', 'CSR net (0.5t_c)', 'Uniform, 25 y', 'Weakest RF (L_c = 2 m)'}; ls = {'-k', '--b', '-.', ':r'};
            for q = 1:4
                [~, ~, Cv] = hg_smith(S, ds{q}, md{k}, T, struct('curve', true, 'nstep', 140, 'dk', 0.02));
                plot(ax, Cv.k * 1e6, Cv.M / 1e12, ls{q});
            end
            if hasFE
                [~, ~, Cv] = hg_smith(S, ds{3}, md{k}, Tf, struct('curve', true, 'nstep', 140, 'dk', 0.02));
                plot(ax, Cv.k * 1e6, Cv.M / 1e12, '-', 'Color', [0.9 0.6 0]); lab{end+1} = 'Uniform, 25 y, FE-calibrated';
            end
            xlabel(ax, 'Curvature (10^{-6} 1/mm)'); ylabel(ax, 'Bending moment (GN m)');
            if k == 1, legend(ax, lab, 'Location', 'southeast', 'FontSize', 6.5, 'Box', 'off', 'Color', 'none'); end
            hg_panel_label(ax, sprintf('(%c) %s', 'A' + k - 1, ifelse(k == 1, 'Hogging', 'Sagging')));
        end
        hg_savefig(f, 'FigM07_moment_curvature');
    end

% ------------------------------------------------------------------ 8: Mu bands vs Lc (CSR and FE)
    function f08()
        f = hg_fig(17.5, 12); md = {'sag', 'hog'}; les = {'CSR', 'FE'}; p = 0;
        for il = 1:2
            for im = 1:2
                p = p + 1; ax = subplot(2, 2, p); hold(ax, 'on'); hm = zeros(1, 4);
                M0 = hg_smith(S, [], md{im}, csrT());
                for a = 1:4
                    T_ = [15 20 25 30]; mu = zeros(1, 7); q5 = mu; q95 = mu; un = 0;
                    for j = 1:7
                        X = mc(les{il}, 'base', 'age', T_(a), LCS(j)); x = double(X.(['Mu_' md{im}]));
                        mu(j) = mean(x) / M0; q5(j) = hg_prctile(x, 5) / M0; q95(j) = hg_prctile(x, 95) / M0; un = X.Mu_uni(im) / M0;
                    end
                    if T_(a) == 25, hb = fill(ax, [LX fliplr(LX)], [q5 fliplr(q95)], col(4, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none'); end
                    hm(a) = plot(ax, LX, mu, 'o-', 'Color', col(a + 1, :), 'MarkerSize', 3, 'MarkerFaceColor', col(a + 1, :)); %#ok<AGROW>
                    hu = plot(ax, [0.15 55], [un un], ':', 'Color', col(a + 1, :), 'LineWidth', 0.7);
                end
                Tn = csrT(); if il == 2, Tn = feT(); end
                Mc = hg_smith(S, 0.5 * el.tc', md{im}, Tn); hc = plot(ax, [0.15 55], [Mc Mc] / M0, '--k');
                setLc(ax); ylabel(ax, 'M_u / M_{u,intact,CSR}'); ylim(ax, [0.5 1.0]);
                if p == 1
                    legend(ax, [hm hb hu hc], {'15 y mean', '20 y mean', '25 y mean', '30 y mean', '25 y, 5–95 %', ...
                        'uniform deduction', 'CSR net (0.5 t_c)'}, 'Location', 'southwest', 'FontSize', 6, 'Box', 'off', 'Color', 'none', 'NumColumns', 2);
                end
                hg_panel_label(ax, sprintf('(%c) %s, %s curves', 'A' + p - 1, ifelse(im == 1, 'Sagging', 'Hogging'), les{il}));
            end
        end
        hg_savefig(f, 'FigM08_Mu_vs_Lc');
    end

% ------------------------------------------------------------------ 9: COV vs Lc
    function f09()
        f = hg_fig(17.5, 6.8); md = {'sag', 'hog'};
        for im = 1:2
            ax = subplot(1, 2, im); hold(ax, 'on'); lg = {};
            for blk = {'base', 'pureSpatial'}
                for a = [15 25]
                    cv = zeros(1, 7);
                    for j = 1:7, x = double(mc('CSR', blk{1}, 'age', a, LCS(j)).(['Mu_' md{im}])); cv(j) = 100 * std(x) / mean(x); end
                    ls = '-'; if strcmp(blk{1}, 'pureSpatial'), ls = '--'; end
                    plot(ax, LX, cv, ['o' ls], 'Color', col(2 + (a == 25) * 2, :), 'MarkerSize', 3); lg{end+1} = sprintf('%d y, %s', a, ifelse(strcmp(blk{1}, 'base'), 'two-level', 'spatial only')); %#ok<AGROW>
                end
            end
            try
                cv = zeros(1, 7); for j = 1:7, x = double(mc('FE', 'base', 'age', 25, LCS(j)).(['Mu_' md{im}])); cv(j) = 100 * std(x) / mean(x); end
                plot(ax, LX, cv, 's-', 'Color', [0.9 0.6 0], 'MarkerSize', 3); lg{end+1} = '25 y, two-level, FE curves';
            catch
            end
            for dsn = {'dS0.2', 'dS0.6'}
                Lq = [0 1 2 5 Inf]; xq = [0.2 1 2 5 40]; cv = zeros(1, 5);
                for j = 1:5, x = double(mc('CSR', dsn{1}, 'age', 25, Lq(j)).(['Mu_' md{im}])); cv(j) = 100 * std(x) / mean(x); end
                plot(ax, xq, cv, ifelse(strcmp(dsn{1}, 'dS0.2'), 'v', '^'), 'Color', [0.5 0.5 0.5], 'MarkerSize', 4); lg{end+1} = ['25 y, \delta_S = ' dsn{1}(3:end)]; %#ok<AGROW>
            end
            setLc(ax); ylabel(ax, 'COV of M_u (%)'); ylim(ax, [0 26]);
            if im == 1, legend(ax, lg, 'Location', 'northwest', 'FontSize', 6, 'Box', 'off', 'Color', 'none', 'NumColumns', 2); end
            hg_panel_label(ax, sprintf('(%c) %s', 'A' + im - 1, ifelse(im == 1, 'Sagging', 'Hogging')));
        end
        hg_savefig(f, 'FigM09_COV_vs_Lc');
    end

% ------------------------------------------------------------------ 10: histograms
    function f10()
        f = hg_fig(17.5, 6); Lq = [0 2 Inf]; Mc = hg_smith(S, 0.5 * el.tc', 'sag', csrT());
        for k = 1:3
            ax = subplot(1, 3, k); hold(ax, 'on'); x = double(mc('CSR', 'base', 'age', 25, Lq(k)).Mu_sag) / 1e12;
            [nh, ce] = hist(x, 40); bar(ax, ce, nh / (numel(x) * (ce(2) - ce(1))), 1, 'FaceColor', [0.7 0.75 0.78], 'EdgeColor', 'w');
            g = linspace(min(x), max(x), 300); m = mean(x); s = std(x);
            plot(ax, g, exp(-0.5 * ((g - m) / s).^2) / (s * sqrt(2*pi)), '-b');
            sl = sqrt(log(1 + (s/m)^2)); ml = log(m) - sl^2/2; plot(ax, g, exp(-0.5 * ((log(g) - ml) / sl).^2) ./ (g * sl * sqrt(2*pi)), '--', 'Color', [0.9 0.5 0]);
            % kernel density
            h = 0.9 * min(s, diff(hg_prctile(x, [25 75])) / 1.34) * numel(x)^(-0.2); kd = zeros(size(g));
            for q = 1:numel(g), kd(q) = mean(exp(-0.5 * ((g(q) - x) / h).^2)) / (h * sqrt(2*pi)); end
            plot(ax, g, kd, '-k', 'LineWidth', 1.3); yl = ylim(ax); plot(ax, [Mc Mc] / 1e12, yl, '-.k', 'LineWidth', 0.8);
            xlabel(ax, 'M_u sagging (GN m)'); if k == 1, ylabel(ax, 'Probability density'); legend(ax, {'MC', 'Normal', 'Lognormal', 'Kernel (used)', 'CSR net'}, 'FontSize', 6, 'Box', 'off', 'Color', 'none', 'Location', 'northwest'); ylim(ax, [0 max(ylim(ax))*1.0]); end
            hg_panel_label(ax, sprintf('(%c) L_c = %s m', 'A' + k - 1, LL{find(LCS == Lq(k))}));
        end
        hg_savefig(f, 'FigM10_histograms');
    end

% ------------------------------------------------------------------ 11: reliability (2-D)
    function f11()
        R = load(fullfile(rd, 'reliability.mat')); RR = R.R; f = hg_fig(17.5, 12); md = {'sag', 'hog'};
        for im = 1:2
            ax = subplot(2, 2, im); hold(ax, 'on'); a5 = [10 15 20 25 30]; ha = zeros(1, 5);
            for a = 1:5
                b = getb(RR, 'CSR', 'base', a5(a), md{im}, 0.5); ha(a) = plot(ax, LX, b, 'o-', 'Color', col(a, :), 'MarkerSize', 3, 'MarkerFaceColor', col(a, :));
                try, bf = getb(RR, 'FE', 'base', a5(a), md{im}, 0.5); plot(ax, LX, bf, 's--', 'Color', col(a, :), 'MarkerSize', 3); catch, end
            end
            plot(ax, [0.15 55], [3.09 3.09], '--k'); setLc(ax); ylabel(ax, 'Annual \beta (GoG, f_{env} = 0.5)'); ylim(ax, [0.5 7.5]);
            if im == 1, legend(ax, ha, arrayfun(@(a) sprintf('%d y', a), a5, 'UniformOutput', false), 'FontSize', 6, 'Box', 'off', 'Location', 'southwest', 'NumColumns', 3, 'Color', 'none'); end
            hg_panel_label(ax, sprintf('(%c) %s (solid CSR, dashed FE curves)', 'A' + im - 1, ifelse(im == 1, 'Sagging', 'Hogging')));
            ax = subplot(2, 2, im + 2); hold(ax, 'on'); Lq = [0 2 10 Inf]; cq = col([1 2 4 5], :); hl = zeros(1, 4);
            for j = 1:4
                b5 = zeros(1, 5); b1 = b5;
                for a = 1:5, b5(a) = getb1(RR, 'CSR', 'base', a5(a), Lq(j), md{im}, 0.5); b1(a) = getb1(RR, 'CSR', 'base', a5(a), Lq(j), md{im}, 1.0); end
                hl(j) = plot(ax, a5, b5, 'o-', 'Color', cq(j, :), 'MarkerSize', 3); plot(ax, a5, b1, '--', 'Color', cq(j, :)); %#ok<AGROW>
            end
            plot(ax, [10 30], [3.09 3.09], '--k'); xlabel(ax, 'Service age (years)'); ylabel(ax, 'Annual \beta'); ylim(ax, [0 7.5]);
            if im == 1, legend(ax, hl, {'L_c = 0', 'L_c = 2 m', 'L_c = 10 m', 'L_c = \infty'}, 'FontSize', 6, 'Box', 'off', 'Location', 'southwest', 'NumColumns', 2, 'Color', 'none'); end
            hg_panel_label(ax, sprintf('(%c) %s; solid GoG, dashed unrestricted', 'C' + im - 1, ifelse(im == 1, 'Sagging', 'Hogging')));
        end
        hg_savefig(f, 'FigM11_reliability');
    end

% ------------------------------------------------------------------ 12: reliability surface (3-D)
    function f12()
        R = load(fullfile(rd, 'reliability.mat')); RR = R.R; a5 = [10 15 20 25 30];
        f = hg_fig(17.5, 8); md = {'sag', 'hog'};
        for im = 1:2
            B = zeros(5, 7); for a = 1:5, B(a, :) = getb(RR, 'CSR', 'base', a5(a), md{im}, 0.5); end
            ax = subplot(1, 2, im); [XX, YY] = meshgrid(log10(LX), a5);
            surf(ax, XX, YY, B, 'EdgeColor', [0.3 0.3 0.3]); hold(ax, 'on');
            surf(ax, XX, YY, 3.09 * ones(size(B)), 'FaceColor', [0.8 0.1 0.1], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
            set(ax, 'XTick', log10(LX), 'XTickLabel', LL); xlabel(ax, 'L_c (m)'); ylabel(ax, 'Age (y)'); zlabel(ax, '\beta');
            colormap(ax, hg_cmap(64)); view(ax, [-50 25]); caxis(ax, [2 6.5]);
            hg_panel_label(ax, sprintf('(%c) %s, GoG; red plane \\beta_T = 3.09', 'A' + im - 1, ifelse(im == 1, 'Sagging', 'Hogging')));
        end
        hg_savefig(f, 'FigM12_reliability_surface_3D');
    end

% ------------------------------------------------------------------ 13: non-conservativeness map
    function f13()
        lev = {'A', 0.1; 'age', 10; 'A', 0.2; 'A', 0.3; 'age', 15; 'A', 0.5; 'age', 20; 'age', 25; 'age', 30};
        fr = zeros(size(lev, 1), 1); for k = 1:size(lev, 1), if strcmp(lev{k, 1}, 'A'), fr(k) = lev{k, 2}; else, fr(k) = (lev{k, 2} - 7.5) / 17.5; end, end
        f = hg_fig(17.5, 8.5); md = {'sag', 'hog'};
        for im = 1:2
            Mc = hg_smith(S, 0.5 * el.tc', md{im}, csrT()); Rm = zeros(size(lev, 1), 7);
            for k = 1:size(lev, 1), for j = 1:7, Rm(k, j) = hg_prctile(double(mc('CSR', 'base', lev{k, 1}, lev{k, 2}, LCS(j)).(['Mu_' md{im}])), 5) / Mc; end, end
            ax = axes('Parent', f, 'Position', [0.13 + 0.49*(im-1) 0.14 0.35 0.74]); imagesc(ax, Rm); set(ax, 'YDir', 'normal'); caxis(ax, [0.6 1.4]); colormap(ax, redblue(64)); hold(ax, 'on');
            contour(ax, Rm, [1 1], 'k', 'LineWidth', 1.3);
            for k = 1:size(Rm, 1), for j = 1:7, text(ax, j, k, sprintf('%.2f', Rm(k, j)), 'HorizontalAlignment', 'center', 'FontSize', 5.5); end, end
            yl = arrayfun(@(k) sprintf('%.2f%s', fr(k), ifelse(strcmp(lev{k, 1}, 'age'), sprintf(' (%d y)', lev{k, 2}), '')), 1:size(lev, 1), 'UniformOutput', false);
            set(ax, 'XTick', 1:7, 'XTickLabel', LL, 'YTick', 1:size(lev, 1), 'YTickLabel', yl, 'FontSize', 7);
            xlabel(ax, 'L_c (m)'); ylabel(ax, 'Mean wastage d_m / t_c'); set(ax, 'XLim', [0.5 7.5], 'YLim', [0.5 size(Rm, 1) + 0.5]);
            hg_panel_label(ax, sprintf('(%c) M_{u,5%%}/M_{u,CSR}, %s', 'A' + im - 1, ifelse(im == 1, 'sagging', 'hogging')));
        end
        hg_savefig(f, 'FigM13_nonconservative_map');
    end

% ------------------------------------------------------------------ 14: collapse sequence (3-D)
    function f14()
        E = load(fullfile(rd, 'extra.mat')); f = hg_fig(17.5, 11); md = {'sag', 'hog'}; wh = {'worst', 'best'}; p = 0;
        for im = 1:2
            for iw = 1:2
                p = p + 1; q = E.Q.(md{im}).(wh{iw}); r = q.first / q.Ku; r(isnan(r) | r > 1) = NaN;
                ax = axes('Parent', f, 'Position', [0.03 + 0.44*(iw-1), 0.53 - 0.47*(im-1), 0.40, 0.40]); v = r; v(isnan(v)) = 1.2;
                hg_extrude_patch(ax, S, v, 4.8, [0.8 1.2]); colormap(ax, [hg_cmap(48); repmat([0.85 0.85 0.85], 16, 1)]);
                view(ax, [-35 22]);
                set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [0 4.8], 'YLim', [-25.5 25.5], 'ZLim', [-0.5 24.5], 'Box', 'off', ...
                    'FontSize', 7, 'XTick', [0 4.8], 'YTick', [-24 0 24], 'ZTick', [0 12 24]);
                hg_panel_label(ax, sprintf('(%c) %s, %s: M_u = %.2f GN m', 'A' + p - 1, ifelse(im == 1, 'Sagging', 'Hogging'), wh{iw}, q.Mu / 1e12));
            end
        end
        cb = colorbar(ax); set(cb, 'Position', [0.91 0.25 0.015 0.5]); ylabel(cb, '\kappa_{fail} / \kappa_u  (grey: intact)', 'FontSize', 8);
        hg_savefig(f, 'FigM14_collapse_sequence_3D');
    end

% ------------------------------------------------------------------ 15: patch scenarios
    function f15()
        E = load(fullfile(rd, 'extra.mat')); P = E.P; f = hg_fig(9, 7); ax = axes(f); hold(ax, 'on');
        rg = {'deck_centre', 'deck_side', 'sheerstrake', 'bottom_centre'}; lab = {'Deck centre (sag)', 'Deck near sheer (sag)', 'Sheer strake (sag)', 'Bottom centre (hog)'}; mk = 'osd^';
        for k = 1:4
            i = strcmp({P.region}, rg{k}) & [P.k_in] == 2; plot(ax, [P(i).width], [P(i).ratio], ['-' mk(k)], 'MarkerSize', 4);
        end
        plot(ax, [1 20], [1 1], 'k'); set(ax, 'XScale', 'log', 'XLim', [0.9 22], 'XTick', [1 2 5 10 20]); xlabel(ax, 'Patch girth width (m)'); ylabel(ax, 'M_u(patch) / M_u(uniform)');
        legend(ax, lab, 'FontSize', 6.5, 'Box', 'off', 'Color', 'none', 'Location', 'southwest'); hg_savefig(f, 'FigM15_patch');
    end

% ------------------------------------------------------------------ 16: verification
    function f16()
        C = load(fullfile(rd, 'checks.mat')); C = C.C; f = hg_fig(17.5, 6.5);
        ax = subplot(1, 2, 1); hold(ax, 'on'); nm = fieldnames(C.conv); ls = {'-', '--', '-.', ':'}; q = 0;
        for k = 1:numel(nm)
            for md = {'sag', 'hog'}
                q = q + 1; x = C.conv.(nm{k}).(md{1}); rm = cumsum(x) ./ (1:numel(x))';
                semilogx(ax, 1:numel(x), rm / rm(end), ls{q});
            end
        end
        set(ax, 'XScale', 'log'); ylim(ax, [0.97 1.03]); plot(ax, [2000 2000], [0.97 1.03], 'Color', [0.6 0.6 0.6]);
        xlabel(ax, 'Number of realisations'); ylabel(ax, 'Running mean / final mean');
        legend(ax, {'L_c = 2 m, sag', 'L_c = 2 m, hog', 'L_c = \infty, sag', 'L_c = \infty, hog'}, 'FontSize', 6.5, 'Box', 'off', 'Color', 'none', 'Location', 'southeast');
        hg_panel_label(ax, '(A) Monte Carlo convergence');
        ax = subplot(1, 2, 2); hold(ax, 'on');
        semilogx(ax, C.kl(:, 1), C.kl(:, 2), 'o-', C.kl(:, 1), C.kl(:, 4), 's--');
        set(ax, 'XScale', 'log'); xlabel(ax, 'L_c (m)'); ylabel(ax, 'KL modes for 95 % variance');
        legend(ax, {'Exponential', 'Squared exponential'}, 'FontSize', 6.5, 'Box', 'off', 'Color', 'none', 'Location', 'southwest'); hg_panel_label(ax, '(B) Karhunen–Loève truncation');
        hg_savefig(f, 'FigM16_verification');
    end
end

function b = getb(RR, les, block, age, mode, fe)
LCS = [0 0.5 1 2 5 10 Inf]; b = zeros(1, 7);
for j = 1:7, b(j) = getb1(RR, les, block, age, LCS(j), mode, fe); end
end
function v = getb1(RR, les, block, age, Lc, mode, fe)
i = find(arrayfun(@(r) strcmp(r.les, les) && strcmp(r.block, block) && r.age == age && isequal(r.Lc, Lc) && strcmp(r.mode, mode) && abs(r.f_env - fe) < 1e-9, RR), 1);
if isempty(i), error('missing reliability %s %s %g %g %s', les, block, age, Lc, mode); end
v = RR(i).beta;
end
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
function c = redblue(n)
h = floor(n/2); r = [linspace(0.70, 1, h)' linspace(0.13, 1, h)' linspace(0.15, 1, h)']; b = [linspace(1, 0.13, h)' linspace(1, 0.40, h)' linspace(1, 0.70, h)'];
c = [r; b];
end
