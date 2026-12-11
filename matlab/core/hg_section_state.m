function [e, zna, sig, A] = hg_section_state(S, d, mode, T, kap)
%HG_SECTION_STATE  Element relative strains e (= eps/epsY), neutral axis and stresses of one
%  realisation d (1 x N) at curvature kap (1/mm), using the same tables as hg_smith.
el = S.el; N = numel(el.z); sgn = 1; if strcmp(mode, 'hog'), sgn = -1; end
tp = el.tp(:)'; tw = el.tw(:)'; tf = el.tf(:)'; d = d(:)';
A = el.b(:)' .* max(tp - d, 0.2*tp) + el.hw(:)' .* (tw > 0) .* max(tw - d, 0.2*tw) + el.bf(:)' .* (tf > 0) .* max(tf - d, 0.2*tf);
r = min(d ./ tp, T.r(end) - 1e-9) / T.dr; k0 = floor(r); w = r - k0;
C = zeros(N, numel(T.e));
for i = 1:N, C(i, :) = (1 - w(i)) * squeeze(T.S(i, k0(i)+1, :))' + w(i) * squeeze(T.S(i, k0(i)+2, :))'; end
epsY = (el.sy ./ el.E)'; sy = el.sy(:)'; z = el.z(:)';
    function s = st(zn)
        e_ = sgn * kap * (z - zn) ./ epsY; s = zeros(1, N);
        tn = e_ < 0; s(tn) = -sy(tn) .* min(-e_(tn), 1);
        cm = find(e_ > 0);
        for q = cm, s(q) = sy(q) * interp1(T.e, C(q, :), min(e_(q), T.e(end))); end
    end
fz = @(zn) sum(st(zn) .* A);
zna = fzero(fz, [min(z) - 1e4, max(z) + 1e4]);
sig = st(zna); e = sgn * kap * (z - zna) ./ epsY;
end
