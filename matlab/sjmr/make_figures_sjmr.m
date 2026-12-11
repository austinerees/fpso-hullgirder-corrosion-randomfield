function make_figures_sjmr(which, outdir)
%MAKE_FIGURES_SJMR  Regenerate every figure of the SJMR/Pomorstvo manuscript in MATLAB (R2024b).
%   >> cd <...>\ETH_HullGirder\matlab\sjmr
%   >> make_figures_sjmr              % all figures
%   >> make_figures_sjmr([1 2])       % selected figures (1-11 main text, 12 = A.1, 13 = A.2-A.4)
%   Data: fig_data_sjmr.mat (every plotted quantity, exported from the result files that the manuscript
%   numbers are taken from by SJMR_Pomorstvo/tools/export_fig_data_sjmr.py).  Figures A.2-A.4 are drawn by
%   ../viz/make_figures_matlab.m from the CalculiX/code_aster results and copied here.
%   Output (default ../../SJMR_Pomorstvo/work/figs): <name>.tiff (300 ppi), .png (300 ppi), .pdf and .svg (vector).
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
if nargin < 1 || isempty(which), which = 1:13; end
if nargin < 2, outdir = fullfile(here, '..', '..', 'SJMR_Pomorstvo', 'work', 'figs'); end
if ~exist(outdir, 'dir'), mkdir(outdir); end
D = load(fullfile(here, 'fig_data_sjmr.mat'));
FN = 'Times New Roman';
LX = [0.2 0.5 1 2 5 10 40]; LL = {'0', '0.5', '1', '2', '5', '10', '\infty'};
COL = [27 79 114; 46 134 193; 133 193 233; 230 126 34; 192 57 43] / 255;    % #1b4f72 #2e86c1 #85c1e9 #e67e22 #c0392b
C = D.cmap.tab10;                                                            % Matplotlib C0..C9
dbar = ['d' char(772)];                                                      % d with macron
W1 = 8.5; W2 = 17.8;                                                         % single / double column (cm)
names = {'Fig01_workflow', 'Fig02_section', 'Fig03_realisations', 'Fig04_moment_curvature', 'Fig05_Mu_bands_vs_Lc', ...
         'Fig06_COV_vs_Lc', 'Fig07_histograms', 'Fig08_beta', 'Fig09_nonconservative_map', 'Fig10_collapse_sequence', ...
         'Fig11_patch', 'FigA1_validation_convergence'};
fns = {@fWorkflow, @fSection, @fReal, @fMK, @fBands, @fCOV, @fHist, @fBeta, @fMap, @fSeq, @fPatch, @fA1};
for kk_ = which
    if kk_ <= 12
        fns{kk_}(); fprintf('%-32s done\n', names{kk_});
    elseif kk_ == 13
        addpath(fullfile(here, '..'), fullfile(here, '..', 'core'), fullfile(here, '..', 'fe'), fullfile(here, '..', 'analysis'), fullfile(here, '..', 'viz'));
        make_figures_matlab([3 4 5]);
        for nm = {'FigM03_FE_validation_MST3', 'FigM04_FE_MST3_3D', 'FigM05_FE_LES_vs_CSR'}
            for ext = {'.tiff', '.png', '.pdf'}
                copyfile(fullfile(here, '..', '..', 'figures', [nm{1} ext{1}]), fullfile(outdir, [nm{1} ext{1}]));
            end
        end
        fprintf('%-32s done\n', 'FigA2-A4 (FE, make_figures_matlab)');
    end
end

% =========================================================================== helpers
    function f = newfig(w, h)
        f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 w h], 'Color', 'w', ...
            'PaperUnits', 'centimeters', 'PaperPosition', [0 0 w h], 'PaperSize', [w h], 'InvertHardcopy', 'off');
        set(f, 'DefaultAxesFontName', FN, 'DefaultTextFontName', FN, 'DefaultAxesFontSize', 9, 'DefaultTextFontSize', 9, ...
            'DefaultAxesLineWidth', 0.6, 'DefaultLineLineWidth', 1.0, 'DefaultAxesBox', 'on', 'DefaultAxesTickDir', 'in', ...
            'DefaultLegendFontName', FN, 'DefaultLegendBox', 'off', 'DefaultAxesTitleFontWeight', 'bold', ...
            'DefaultAxesTitleFontSizeMultiplier', 1, 'DefaultAxesLabelFontSizeMultiplier', 1);
    end
    function save_(f, name)
        set(findall(f, '-property', 'FontName'), 'FontName', FN);
        b = fullfile(outdir, name);
        print(f, [b '.tiff'], '-dtiff', '-r300');
        print(f, [b '.png'], '-dpng', '-r300');
        exportgraphics(f, [b '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'white');
        print(f, [b '.svg'], '-dsvg', '-vector');
        close(f);
    end
    function ttl(ax, s, fs)
        if nargin < 3, fs = 9; end
        title(ax, s, 'FontWeight', 'bold', 'FontSize', fs); ax.TitleHorizontalAlignment = 'left';
    end
    function setLc(ax)
        set(ax, 'XScale', 'log', 'XTick', LX, 'XTickLabel', LL, 'XLim', [0.15 55], 'XMinorTick', 'off');
        xlabel(ax, 'Correlation length {\itL}_c (m)');
    end
    function t = tiles(f, r, c)
        t = tiledlayout(f, r, c, 'TileSpacing', 'compact', 'Padding', 'compact');
    end
    function secax(ax)
        set(ax, 'XLim', [-26 26], 'YLim', [-1.5 25], 'DataAspectRatio', [1 1 1]);
    end
    function s = mlab(mode)
        if strcmp(mode, 'sag'), s = 'Sagging'; else, s = 'Hogging'; end
    end

% =========================================================================== Figure 1: workflow
    function fWorkflow()
        w = 17.8; h = 10.2; f = newfig(w, h);
        ax = axes(f, 'Units', 'normalized', 'Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, 'off');
        set(ax, 'XLim', [0 w], 'YLim', [0 h], 'DataAspectRatio', [1 1 1]);
        cx = [0.2 4.55 9.1 13.55]; cw = [3.75 4.15 4.0 3.75];               % column x and width (cm)
        tint = [0.93 0.95 0.98; 0.92 0.96 0.93; 0.99 0.95 0.90; 0.97 0.92 0.92];
        edge = [0.18 0.33 0.55; 0.20 0.45 0.25; 0.70 0.40 0.10; 0.60 0.15 0.15];
        hd = {'Inputs', 'Stochastic capacity model', 'Statistics and reliability', 'Decision outputs'};
        for j = 1:4
            text(ax, cx(j) + cw(j)/2, 9.75, hd{j}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 8.5, 'Color', edge(j, :));
            plot(ax, cx(j) + [0 cw(j)], [9.45 9.45], '-', 'Color', edge(j, :), 'LineWidth', 1.0);
        end
        % ---- column 1: inputs (four boxes)
        y1 = [7.3 5.05 2.8 0.55]; h1 = 1.85;
        box(1, y1(1), h1, 'Corrosion data', {'CSR corrosion addition {\itt}_c', ['mean wastage ' dbar '({\itT}), {\itT} = 10-30 y'], '\delta_G = 0.3, \delta_S = 0.4'});
        box(1, y1(2), h1, 'Midship section', {'representative Suezmax FPSO', '393 Smith elements', 'AH32/AH36 steel (Table 1)'});
        box(1, y1(3), h1, 'Rule reference', {'CSR net scantlings (0.5{\itt}_c)', ['uniform deduction, same ' dbar], 'IACS UR S7/S11 loads'});
        box(1, y1(4), h1, 'Wave climate', {'Gumbel wave moment', '{\itf}_{env} = 0.5 (Gulf of Guinea)', '{\itf}_{env} = 1.0 (unrestricted)'});
        % ---- columns 2-4 (three boxes each)
        y2 = [6.85 4.15 1.45]; h2 = 2.15;
        box(2, y2(1), h2, 'Two-level wastage field  (2.3)', {['{\itd}_i = ' dbar ' {\itG S}_i  (lognormal)'], 'KL expansion, {\itL}_c \in [0, \infty)', 'LHS, 2 000 realisations per case'});
        box(2, y2(2), h2, 'Progressive collapse  (2.2)', {'Smith method, CSR LES curves', 'FE-calibrated LES variant', '444 cases \rightarrow {\itM}_u samples'});
        box(2, y2(3), h2, 'Verification and validation  (3.1)', {'MST-3 test and NLFEM', 'CalculiX / code\_aster panels', 'Monte Carlo convergence'});
        box(3, y2(1), h2, 'Capacity statistics  (3.3)', {'mean, COV, 5 % fractile {\itM}_{u,5%}', 'AIC fit: normal, lognormal,', 'Weibull, left Gumbel'});
        box(3, y2(2), h2, 'Annual reliability  (2.4, 3.4)', {'limit state with model and', 'load uncertainties; FORM + IS', 'bootstrap 95 % CI of \beta'});
        box(3, y2(3), h2, 'Robustness  (App. A)', {'\delta_S = 0.2 / 0.6; spatial-only field', 'squared-exponential kernel', 'FE-calibrated LES'});
        box(4, y2(1), h2, 'Non-conservatism map  (3.5)', {'{\itM}_{u,5%} / {\itM}_{u,CSR} vs ', [dbar '/{\itt}_c and {\itL}_c'], ['CSR unsafe once ' dbar ' > 0.3{\itt}_c']});
        box(4, y2(2), h2, 'Critical correlation length', {'\beta({\itL}_c, {\itT}) vs target 3.09', '{\itL}_c^* \approx 10 m: half of the', 'spatial scatter realised'});
        box(4, y2(3), h2, 'FPSO life extension  (4.2)', {'estimate {\itL}_c from gauging', 'semivariograms; use {\itM}_{u,5%}', 'in residual-strength checks'});
        % ---- arrows
        R = @(j) cx(j) + cw(j); Lft = @(j) cx(j); Mx = @(j) cx(j) + cw(j)/2;
        arr([R(1) Lft(2)], [1 1] * (y1(1) + h1/2));                                      % corrosion -> field
        arr([R(1) Lft(2)], [1 1] * (y1(2) + h1/2 - 0.3));                                % section -> collapse
        arr([R(1) R(1)+0.3 R(1)+0.3 Lft(2)], [y1(3)+h1/2 y1(3)+h1/2 y2(2)+0.45 y2(2)+0.45]);   % rule ref -> collapse
        arr([Mx(2) Mx(2)], [y2(1) y2(2)+h2]);                                            % field -> collapse
        arr([Mx(2) Mx(2)], [y2(3)+h2 y2(2)], '--');                                      % V&V -> collapse
        xg = (R(2) + Lft(3)) / 2;
        arr([R(2) xg xg Lft(3)], [y2(2)+h2-0.45 y2(2)+h2-0.45 y2(1)+h2/2 y2(1)+h2/2]);    % collapse -> statistics
        arr([Mx(3) Mx(3)], [y2(1) y2(2)+h2]);                                            % statistics -> reliability
        arr([R(1) xg-0.12 xg-0.12 Lft(3)], [1.05 1.05 y2(2)+0.5 y2(2)+0.5]);  % wave climate -> reliability
        arr([Mx(3) Mx(3)], [y2(3)+h2 y2(2)], '--');                                      % robustness -> reliability
        arr([R(3) Lft(4)], [1 1] * (y2(1) + h2/2));                                      % statistics -> map
        arr([R(3) Lft(4)], [1 1] * (y2(2) + h2/2));                                      % reliability -> Lc*
        arr([Mx(4) Mx(4)], [y2(2) y2(3)+h2]);                                            % Lc* -> life extension
        xr = R(4) + 0.14;
        arr([R(4) xr xr R(4)], [y2(1)+h2/2-0.5 y2(1)+h2/2-0.5 y2(3)+h2/2 y2(3)+h2/2]);    % map -> life extension
        save_(f, 'Fig01_workflow');
        function box(j, y, hh, head, body)
            rectangle(ax, 'Position', [cx(j) y cw(j) hh], 'Curvature', [0.06 0.12], 'FaceColor', tint(j, :), ...
                'EdgeColor', edge(j, :), 'LineWidth', 0.9);
            text(ax, cx(j) + cw(j)/2, y + hh - 0.33, head, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
                'FontSize', 7.6, 'Color', edge(j, :) * 0.8);
            nb = numel(body); gap = (hh - 0.62) / nb;
            for i = 1:nb
                text(ax, cx(j) + cw(j)/2, y + hh - 0.62 - (i - 0.5) * gap, body{i}, 'HorizontalAlignment', 'center', ...
                    'FontSize', 7, 'Color', [0.1 0.1 0.1]);
            end
        end
        function arr(xs, ys, ls)
            if nargin < 3, ls = '-'; end
            plot(ax, xs, ys, ls, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8);
            dx = xs(end) - xs(end-1); dy = ys(end) - ys(end-1); L = hypot(dx, dy); ux = dx / L; uy = dy / L;
            a = 0.2; b = 0.075; tip = [xs(end) ys(end)];
            P = [tip; tip - a*[ux uy] + b*[-uy ux]; tip - a*[ux uy] - b*[-uy ux]];
            patch(ax, P(:, 1), P(:, 2), [0.25 0.25 0.25], 'EdgeColor', 'none');
        end
    end

% =========================================================================== Figure 2: midship section
    function fSection()
        f = newfig(W2, 7.4); ax = axes(f); hold(ax, 'on');
        lab = {'Deck', 'Bottom shell', 'Inner bottom', 'Side shell', 'Inner side', 'CL bulkhead', 'Girders', 'Stringers', 'Bilge', 'Hard corners'};
        mk = {'^', '^', '^', '^', '^', '^', '|', '_', 'o', 's'};
        sec = D.sec; hs = gobjects(1, 10);
        for g = 1:10
            i = sec.gid == g; sz = 7; if g == 10, sz = 12; end
            hs(g) = scatter(ax, sec.y(i), sec.z(i), sz, C(g, :), mk{g}, 'LineWidth', 0.6, 'DisplayName', lab{g});
            if ~ismember(mk{g}, {'|', '_'}), set(hs(g), 'MarkerFaceColor', C(g, :)); end
        end
        secax(ax); xlabel(ax, '{\ity} (m)'); ylabel(ax, '{\itz} above baseline (m)');
        title(ax, '393 Smith elements; {\itL} = 264 m, {\itB} = 48 m, {\itD} = 23.2 m (representative, author-defined)', 'FontSize', 8, 'FontWeight', 'normal');
        lg = legend(ax, hs, 'NumColumns', 1, 'FontSize', 7, 'Location', 'eastoutside'); lg.ItemTokenSize = [10 10];
        save_(f, 'Fig02_section');
    end

% =========================================================================== Figure 3: realisations
    function fReal()
        f = newfig(W2, 4.6); t = tiles(f, 1, 3); nm = {'L05', 'L2', 'L10'}; lc = [0.5 2 10];
        for j = 1:3
            ax = nexttile(t); s = D.real.(nm{j});
            scatter(ax, D.sec.y, D.sec.z, 5, s, 'filled'); colormap(ax, D.cmap.magma_r); clim(ax, [0.3 2.0]);
            secax(ax); ttl(ax, sprintf('(%s) {\\itL}_c = %g m', 'A' + j - 1, lc(j))); xlabel(ax, '{\ity} (m)');
            if j == 1, ylabel(ax, '{\itz} (m)'); else, set(ax, 'YTickLabel', []); end
        end
        cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = ['Spatial factor {\itS}_i = {\itd}_i / ' dbar '_i'];
        save_(f, 'Fig03_realisations');
    end

% =========================================================================== Figure 4: moment-curvature
    function fMK()
        f = newfig(W2, 6.6); t = tiles(f, 1, 2); md = {'hog', 'sag'};
        sty = {'intact', '-', [0 0 0], 1.0, 'Intact (gross)'; 'net', '--', C(1, :), 1.0, 'CSR net (0.5{\itt}_c)';
               'unif25', '-.', C(2, :), 1.0, ['Uniform, 25 years (' dbar ' = {\itt}_c)']; ...
               'worst', ':', C(4, :), 1.2, 'Random field, weakest of 2000 ({\itL}_c = 2 m)'};
        for j = 1:2
            ax = nexttile(t); hold(ax, 'on'); sg = 1; if strcmp(md{j}, 'sag'), sg = -1; end
            for q = 1:4
                c = D.mk.(md{j}).(sty{q, 1});
                plot(ax, sg * c.k * 1e6, sg * c.M / 1e12, sty{q, 2}, 'Color', sty{q, 3}, 'LineWidth', sty{q, 4}, 'DisplayName', sty{q, 5});
            end
            xlabel(ax, 'Curvature (10^{-3} 1/m)'); ylabel(ax, 'Bending moment (GN m)'); ttl(ax, sprintf('(%s) %s', 'A' + j - 1, mlab(md{j})));
            if j == 1, legend(ax, 'FontSize', 6.5, 'Location', 'southeast'); end
        end
        save_(f, 'Fig04_moment_curvature');
    end

% =========================================================================== Figure 5: mean and band of Mu
    function fBands()
        f = newfig(W2, 6.9); t = tiles(f, 1, 2); md = {'sag', 'hog'}; TT = [15 20 25 30];
        for j = 1:2
            ax = nexttile(t); hold(ax, 'on'); B = D.bands.(md{j}); hh = gobjects(0);
            for q = 1:4
                c = COL(q + 1, :); r = B.(sprintf('T%d', TT(q)));
                if TT(q) == 25
                    hh(end+1) = fill(ax, [r.x' fliplr(r.x')], [r.q05' fliplr(r.q95')], c, 'FaceAlpha', 0.25, 'EdgeColor', 'none', ...
                        'DisplayName', '5-95 % band, 25 years'); %#ok<AGROW>
                end
                hh(end+1) = plot(ax, r.x, r.mean, 'o-', 'Color', c, 'MarkerSize', 3, 'MarkerFaceColor', c, 'DisplayName', sprintf('%d years', TT(q))); %#ok<AGROW>
                yline(ax, r.unif, ':', 'Color', c, 'LineWidth', 0.8);
            end
            hh(end+1) = yline(ax, D.csr.(md{j}) / D.intact.(md{j}), '--k', 'LineWidth', 1, 'DisplayName', 'CSR net (0.5{\itt}_c)'); %#ok<AGROW>
            setLc(ax); ylabel(ax, '{\itM}_u / {\itM}_{u,intact}'); ttl(ax, sprintf('(%s) %s', 'A' + j - 1, mlab(md{j})));
            if j == 1, legend(ax, hh, 'FontSize', 6.5, 'Location', 'southwest', 'NumColumns', 2); end
        end
        save_(f, 'Fig05_Mu_bands_vs_Lc');
    end

% =========================================================================== Figure 6: COV
    function fCOV()
        f = newfig(W2, 6.4); t = tiles(f, 1, 2); md = {'sag', 'hog'};
        for j = 1:2
            ax = nexttile(t); hold(ax, 'on'); V = D.cov.(md{j});
            bl = {'base', '-', 'two-level (\delta_G=0.3, \delta_S=0.4)'; 'pureSpatial', '--', 'spatial only (\delta_G=0, \delta_S=0.5)'};
            for b = 1:2
                for T = [15 25]
                    c = COL(2, :); if T == 25, c = COL(4, :); end
                    plot(ax, V.(sprintf('%s_T%d_x', bl{b, 1}, T)), V.(sprintf('%s_T%d', bl{b, 1}, T)), bl{b, 2}, 'Marker', 'o', 'MarkerSize', 3, 'MarkerFaceColor', c, ...
                        'Color', c, 'DisplayName', sprintf('%d y, %s', T, bl{b, 3}));
                end
            end
            plot(ax, V.dS02_x, V.dS02, 'v', 'Color', [0.5 0.5 0.5], 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerSize', 3.5, 'DisplayName', '25 y, two-level, \delta_S=0.2');
            plot(ax, V.dS06_x, V.dS06, '^', 'Color', [0.5 0.5 0.5], 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerSize', 3.5, 'DisplayName', '25 y, two-level, \delta_S=0.6');
            setLc(ax); ylim(ax, [0 16.5]); ylabel(ax, 'COV of {\itM}_u (%)'); ttl(ax, sprintf('(%s) %s', 'A' + j - 1, mlab(md{j})));
            if j == 2, legend(ax, 'FontSize', 6, 'Location', 'northwest'); end
        end
        save_(f, 'Fig06_COV_vs_Lc');
    end

% =========================================================================== Figure 7: histograms
    function fHist()
        f = newfig(W2, 5.9); t = tiles(f, 1, 3); nm = {'L0', 'L2', 'Linf'}; ll = {'0', '2', '\infty'};
        fam = {'normal', '-', 'normal'; 'lognormal', '--', 'lognormal'; 'weibull_min', '-.', 'Weibull'; 'gumbel_l', ':', 'Gumbel (left)'};
        for j = 1:3
            ax = nexttile(t); hold(ax, 'on'); H = D.hist.(nm{j});
            histogram(ax, H.x, 40, 'Normalization', 'pdf', 'FaceColor', [0.667 0.718 0.722], 'EdgeColor', 'w', 'LineWidth', 0.3, 'FaceAlpha', 1, 'HandleVisibility', 'off');
            for q = 1:4
                y = H.(fam{q, 1}); if all(isnan(y)), continue, end
                s = fam{q, 3}; if strcmp(strtrim(H.best), fam{q, 1}), s = [s ' *']; end
                plot(ax, H.g, y, fam{q, 2}, 'Color', C(q, :), 'DisplayName', s);
            end
            xline(ax, D.csr.sag / 1e12, '-.k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
            yl = ylim(ax); ylim(ax, [0 1.3 * yl(2)]); ttl(ax, sprintf('(%s) {\\itL}_c = %s m', 'A' + j - 1, ll{j})); xlabel(ax, '{\itM}_u sagging (GN m)');
            if j == 1, ylabel(ax, 'Probability density'); legend(ax, 'FontSize', 6.5, 'Location', 'northwest'); end
        end
        save_(f, 'Fig07_histograms');
    end

% =========================================================================== Figure 8: reliability index
    function fBeta()
        f = newfig(W2, 11.7); t = tiles(f, 2, 2); md = {'sag', 'hog'}; TT = [10 15 20 25 30];
        nm = {'L0', 'L2', 'L10', 'Linf'}; ll = {'0', '2', '10', '\infty'}; cc = COL([1 2 4 5], :);
        for j = 1:2
            ax = nexttile(t, j); hold(ax, 'on'); Bt = D.beta.(md{j});
            for q = 1:5
                plot(ax, Bt.(sprintf('T%d_x', TT(q))), Bt.(sprintf('T%d_is', TT(q))), 'o-', 'Color', COL(q, :), 'MarkerSize', 3, 'MarkerFaceColor', COL(q, :), 'DisplayName', sprintf('%d y', TT(q)));
                plot(ax, Bt.(sprintf('T%d_x', TT(q))), Bt.(sprintf('T%d_form', TT(q))), 'x', 'Color', COL(q, :), 'MarkerSize', 4, 'HandleVisibility', 'off');
            end
            yline(ax, D.beta_T, '--k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
            yline(ax, Bt.ref_csr, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
            setLc(ax); ylabel(ax, 'Annual \beta (GoG, {\itf}_{env} = 0.5)'); ttl(ax, sprintf('(%s) %s', 'A' + j - 1, mlab(md{j})));
            yl = ylim(ax); ylim(ax, [1.5 yl(2)]);
            if j == 1, legend(ax, 'FontSize', 6.5, 'NumColumns', 3, 'Location', 'southwest'); end
            ax = nexttile(t, j + 2); hold(ax, 'on');
            for q = 1:4
                plot(ax, Bt.([nm{q} '_gog_age']), Bt.([nm{q} '_gog']), 'o-', 'Color', cc(q, :), 'MarkerSize', 3, 'MarkerFaceColor', cc(q, :), ...
                    'DisplayName', sprintf('{\\itL}_c = %s m', ll{q}));
                plot(ax, Bt.([nm{q} '_unr_age']), Bt.([nm{q} '_unr']), '--', 'Color', cc(q, :), 'LineWidth', 0.8, 'HandleVisibility', 'off');
            end
            yline(ax, 3.09, '--k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
            xlabel(ax, 'Service age (years)'); ylabel(ax, 'Annual \beta');
            ttl(ax, sprintf('(%s) %s; solid GoG, dashed unrestricted', 'C' + j - 1, mlab(md{j})), 8);
            if j == 1, legend(ax, 'FontSize', 6.5, 'Location', 'southwest', 'NumColumns', 2); end
        end
        save_(f, 'Fig08_beta');
    end

% =========================================================================== Figure 9: non-conservatism map
    function fMap()
        f = newfig(W2, 9.7); t = tiles(f, 1, 2); md = {'sag', 'hog'}; yl = cellstr(D.map.ylab);
        for j = 1:2
            ax = nexttile(t); hold(ax, 'on'); Rm = D.map.(md{j}); [ni, nj] = size(Rm);
            imagesc(ax, 1:nj, 1:ni, Rm); colormap(ax, D.cmap.RdBu); clim(ax, [0.6 1.4]);
            contour(ax, 1:nj, 1:ni, Rm, [1 1], 'k', 'LineWidth', 1.2);
            for i = 1:ni
                for k = 1:nj
                    dark = Rm(i, k) < 0.88;                               % dark-red cells: white bold label, otherwise black
                    if dark, tc = [1 1 1]; fw = 'bold'; else, tc = [0 0 0]; fw = 'normal'; end
                    text(ax, k, i, sprintf('%.2f', Rm(i, k)), 'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', tc, 'FontWeight', fw);
                end
            end
            set(ax, 'YDir', 'normal', 'XLim', [0.5 nj + 0.5], 'YLim', [0.5 ni + 0.5], 'XTick', 1:nj, 'XTickLabel', LL, 'YTick', 1:ni, 'Layer', 'top');
            ax.YAxis.FontSize = 6.5; set(ax, 'YTickLabel', yl);
            xlabel(ax, '{\itL}_c (m)', 'FontSize', 9); ylabel(ax, ['Mean wastage ' dbar '/{\itt}_c (service age)'], 'FontSize', 9);
            if j == 2, ylabel(ax, ''); end
            ttl(ax, sprintf('(%s) {\\itM}_{u,5%%}/{\\itM}_{u,CSR}, %s', 'A' + j - 1, lower(mlab(md{j}))), 8);
        end
        save_(f, 'Fig09_nonconservative_map');
    end

% =========================================================================== Figure 10: collapse sequence
    function fSeq()
        f = newfig(W2, 10.2); t = tiles(f, 2, 2); md = {'sag', 'hog'}; wh = {'worst', 'best'};
        for i = 1:2
            for j = 1:2
                ax = nexttile(t); hold(ax, 'on'); q = D.seq.(md{i}).(wh{j});
                r = q.first / q.Ku; r(q.first <= 0) = NaN; ok = ~isnan(r) & r <= 1.0;
                scatter(ax, D.sec.y(~ok), D.sec.z(~ok), 5, [0.83 0.83 0.83], 'filled');
                scatter(ax, D.sec.y(ok), D.sec.z(ok), 9, r(ok), 'filled'); colormap(ax, D.cmap.viridis); clim(ax, [0.8 1.0]);
                secax(ax);
                ttl(ax, sprintf('(%s) %s, %s: {\\itM}_u = %.2f GN m', 'A' + 2*(i-1) + j - 1, mlab(md{i}), wh{j}, q.Mu / 1e12), 8);
                if i == 2, xlabel(ax, '{\ity} (m)'); end
                if j == 1, ylabel(ax, '{\itz} (m)'); end
            end
        end
        cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'Curvature at element failure / \kappa_u';
        save_(f, 'Fig10_collapse_sequence');
    end

% =========================================================================== Figure 11: patch wastage
    function fPatch()
        f = newfig(W1, 6.4); ax = axes(f); hold(ax, 'on');
        rg = {'deck_centre', 'o', 'Deck, centre (sag)'; 'deck_side', 's', 'Deck, near sheer (sag)';
              'sheerstrake', '^', 'Sheer strake (sag)'; 'bottom_centre', 'd', 'Bottom, centre (hog)'};
        for q = 1:4
            p = D.patch.(rg{q, 1});
            plot(ax, p.w, p.r, ['-' rg{q, 2}], 'Color', C(q, :), 'MarkerFaceColor', C(q, :), 'MarkerSize', 3.5, 'DisplayName', rg{q, 3});
        end
        yline(ax, 1, 'k', 'LineWidth', 0.6, 'HandleVisibility', 'off');
        set(ax, 'XScale', 'log', 'XTick', [1 2 5 10 20], 'XLim', [0.85 24], 'XMinorTick', 'off'); xlabel(ax, 'Patch girth width (m)'); ylabel(ax, '{\itM}_u(patch) / {\itM}_u(uniform)');
        legend(ax, 'FontSize', 6.5, 'Location', 'best');
        save_(f, 'Fig11_patch');
    end

% =========================================================================== Figure A.1
    function fA1()
        f = newfig(W2, 6.6); t = tiles(f, 1, 2); A = D.A1;
        ax = nexttile(t); hold(ax, 'on');
        plot(ax, A.k, A.M, 'k-', 'LineWidth', 1.1, 'DisplayName', 'Present Smith (CSR LES)');
        yline(ax, A.test, '--', 'Color', C(4, :), 'LineWidth', 1, 'DisplayName', 'Test {\itM}_u (Nishihara MST-3)');
        yline(ax, A.nlfem, ':', 'Color', C(1, :), 'LineWidth', 1, 'DisplayName', 'NLFEM {\itM}_u (Shi et al.)');
        xlabel(ax, 'Curvature (1/m)'); ylabel(ax, 'Bending moment (10^8 N mm)'); ttl(ax, '(A) Validation, MST-3 box girder');
        legend(ax, 'FontSize', 6.5, 'Location', 'southeast');
        ax = nexttile(t); hold(ax, 'on'); keys = cellstr(A.conv.keys); ls = {'-', '--', '-.', ':'};
        for q = 1:numel(keys)
            y = A.conv.(sprintf('c%d', q)); s = strrep(strrep(strrep(keys{q}, '_', ' '), ' Lc', ', {\itL}_c = '), 'inf', '\infty');
            plot(ax, 1:numel(y), y, ls{q}, 'Color', C(q, :), 'DisplayName', [s ' m']);
        end
        set(ax, 'XScale', 'log'); ylim(ax, [0.97 1.03]); xline(ax, 2000, 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6, 'HandleVisibility', 'off');
        xlabel(ax, 'Number of realisations'); ylabel(ax, 'Running mean / final mean'); ttl(ax, '(B) Monte Carlo convergence');
        legend(ax, 'FontSize', 6.5, 'Location', 'northeast');
        save_(f, 'FigA1_validation_convergence');
    end
end
