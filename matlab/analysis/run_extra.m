function run_extra()
%RUN_EXTRA  Deterministic patch-wastage scenarios and element-collapse sequences of the weakest and
%  strongest realisations (25 y, Lc = 2 m), for CSR and (if available) FE-calibrated LES.
here = fileparts(fileparts(mfilename('fullpath')));
S = hg_fpso_section(); el = S.el; T = hg_les_table(S.el); D = S.D; B = S.B;
A0 = el.b .* el.tp + el.hw .* el.tw + el.bf .* el.tf; m = el.tc;
P = struct('mode', {}, 'region', {}, 'width', {}, 'k_in', {}, 'ratio', {});
for mode = {'sag', 'hog'}
    Mun = hg_smith(S, m', mode{1}, T);
    if strcmp(mode{1}, 'sag'), regs = {'deck_centre', 'deck_side', 'sheerstrake'}; else, regs = {'bottom_centre'}; end
    for rg = regs
        for W = [1 2 5 10 20]
            for kin = [1.5 2 3]
                switch rg{1}
                    case 'deck_centre', in = abs(el.z - D) < 1 & abs(el.y) <= W*500;
                    case 'deck_side', in = abs(el.z - D) < 1 & abs(el.y) >= B/2 - W*1000;
                    case 'sheerstrake', in = abs(abs(el.y) - B/2) < 1 & el.z >= D - W*1000;
                    case 'bottom_centre', in = abs(el.z) < 1 & abs(el.y) <= W*500;
                end
                w = A0 .* m; kout = (sum(w) - kin * sum(w(in))) / sum(w(~in));
                d = m .* (in * kin + ~in * max(kout, 0));
                P(end+1) = struct('mode', mode{1}, 'region', rg{1}, 'width', W, 'k_in', kin, 'ratio', hg_smith(S, d', mode{1}, T) / Mun); %#ok<AGROW>
            end
        end
    end
end
% collapse sequences
Q = struct();
[Dr, ~] = hg_wastage(S, m, 2, 2000, 424242, 0.3, 0.4);
for mode = {'sag', 'hog'}
    Mu = hg_smith(S, Dr, mode{1}, T); [~, iw] = min(Mu); [~, ib] = max(Mu);
    for which = {'worst', 'best', 'intact'}
        switch which{1}, case 'worst', d = Dr(iw, :); case 'best', d = Dr(ib, :); otherwise, d = zeros(1, S.N); end
        [Mk, Kk, Cv] = hg_smith(S, d, mode{1}, T, struct('curve', true, 'nstep', 160, 'dk', 0.015));
        % strain at peak of each element's LES (table, interpolated in d)
        epk = zeros(S.N, 1);
        for i = 1:S.N
            r = min(d(i) / el.tp(i), T.r(end) - 1e-9) / T.dr; k0 = floor(r); ww = r - k0;
            c = (1 - ww) * squeeze(T.S(i, k0+1, :)) + ww * squeeze(T.S(i, k0+2, :));
            [cm, j] = max(c); epk(i) = T.e(j); if cm > 0.999, epk(i) = 1; end
        end
        first = nan(S.N, 1);
        for s = 1:numel(Cv.k)
            e = hg_section_state(S, d, mode{1}, T, Cv.k(s));
            hit = isnan(first) & ((e(:) > 0 & e(:) >= epk) | (e(:) < 0 & e(:) <= -1));
            first(hit) = Cv.k(s);
            if Cv.k(s) > 1.2 * Kk, break; end
        end
        Q.(mode{1}).(which{1}) = struct('d', d, 'Mu', Mk, 'Ku', Kk, 'k', Cv.k, 'M', Cv.M, 'first', first);
    end
end
save('-mat', fullfile(here, 'results', 'extra.mat'), 'P', 'Q');
fprintf('patch ratio range %.3f - %.3f\n', min([P.ratio]), max([P.ratio]));
end
