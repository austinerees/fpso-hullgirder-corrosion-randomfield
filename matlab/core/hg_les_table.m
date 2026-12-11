function T = hg_les_table(el, opt)
%HG_LES_TABLE  Tabulated LES curves sigma/sigma_Y(e) for every element and a grid of thickness
%  reductions r = d/tp (fraction of as-built plate thickness).  T.S is N x nr x ne.
%  opt.fe (optional): struct array of FE curves {grp, d (mm), e, s} used to calibrate the CSR curves of
%  the matching element group:  s_cal(e,d) = s_CSR(e,d) * s_FE(e,dc)/s_CSR(e,dc), dc = clamp(d, FE range).
if nargin < 2, opt = struct(); end
de = 0.01; T.e = 0:de:5; T.de = de;
dr = 0.02; T.r = 0:dr:0.6; T.dr = dr;
N = numel(el.z); ne = numel(T.e); nr = numel(T.r);
T.S = zeros(N, nr, ne);
E = repmat(T.e, N, 1);
for k = 1:nr
    p = hg_elem_props(el, T.r(k) * el.tp);
    q = expand(p, ne);
    T.S(:, k, :) = reshape(hg_les_csr(E, q) ./ repmat(el.sy(:), 1, ne), N, 1, ne);
end
T.calibrated = false;
if isfield(opt, 'fe') && ~isempty(opt.fe)
    for f = 1:numel(opt.fe)
        FE = opt.fe(f);
        if strcmp(FE.grp, '*'), idx = find(el.kind == 0); else, idx = find(strcmp(el.grp, FE.grp) & el.kind == 0); end
        if isempty(idx), continue; end
        for k = 1:nr
            d = T.r(k) * el.tp(idx);
            dc = min(max(d, min(FE.d)), max(FE.d));
            p = hg_elem_props(subel(el, idx), dc); q = expand(p, ne);
            scsr_c = hg_les_csr(repmat(T.e, numel(idx), 1), q) ./ repmat(el.sy(idx), 1, ne);
            sfe_c = zeros(numel(idx), ne);
            for ii = 1:numel(idx)
                sfe_c(ii, :) = interp_fe(FE, dc(ii), T.e);
            end
            ratio = sfe_c ./ max(scsr_c, 1e-6); ratio(:, T.e == 0) = 1;
            % beyond the end of an FE run (post-collapse termination, or e > FE.e(end)) the
            % FE/CSR ratio is held at its last computed value
            for ii = 1:numel(idx)
                jl = find(isfinite(ratio(ii, :)), 1, 'last'); ratio(ii, jl+1:end) = ratio(ii, jl);
            end
            T.S(idx, k, :) = reshape(squeeze(T.S(idx, k, :)) .* ratio, numel(idx), 1, ne);
        end
    end
    T.calibrated = true;
end
end

function q = expand(p, ne)
f = fieldnames(p); q = struct();
for k = 1:numel(f), q.(f{k}) = repmat(p.(f{k})(:), 1, ne); end
end

function s = subel(el, idx)
f = fieldnames(el); s = struct();
for k = 1:numel(f), v = el.(f{k}); if iscell(v), s.(f{k}) = v(idx); else, s.(f{k}) = v(idx); end, end
end

function s = interp_fe(FE, d, e)
% FE.d (1 x nd), FE.e (1 x m), FE.s (nd x m) normalised curves (NaN after the end of a run);
% linear in d and e; NaN beyond the computed range (handled by the caller)
dd = FE.d;
if numel(dd) == 1, c = FE.s(1, :);
else
    j = find(dd <= d, 1, 'last'); if isempty(j), j = 1; end; j = min(j, numel(dd) - 1);
    w = (d - dd(j)) / (dd(j+1) - dd(j)); w = min(max(w, 0), 1);
    c = (1 - w) * FE.s(j, :) + w * FE.s(j+1, :);
end
s = interp1(FE.e, c, e, 'linear', NaN);
s(e == 0) = 0;
end
