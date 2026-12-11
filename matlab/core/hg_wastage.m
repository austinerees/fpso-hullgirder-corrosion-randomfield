function [D, info] = hg_wastage(S, m, Lc, n, seed, dG, dS, opt)
%HG_WASTAGE  Two-level lognormal corrosion wastage d_i = m_i G S_i (mm), n x N.
%  G: ship-level factor (mean 1, COV dG); S_i: spatial field (mean 1, COV dS) with correlation length
%  Lc (m) from a KL expansion (Lc = 0: independent; Lc = Inf: fully correlated).  LHS sampling.
if nargin < 8, opt = struct(); end
kernel = 'exp'; if isfield(opt, 'kernel'), kernel = opt.kernel; end
cap = 0.6; if isfield(opt, 'cap'), cap = opt.cap; end
el = S.el; N = numel(el.z); rs = hg_rng(seed);
if Lc == 0
    Z = hg_lhs_normal(n, N, rs); K = N; en = 1;
elseif isinf(Lc)
    Z = repmat(hg_lhs_normal(n, 1, rs), 1, N); K = 1; en = 1;
else
    [Bm, K, en] = hg_kl_basis(el.y, el.z, Lc, kernel, 0.95);
    Z = hg_lhs_normal(n, K, rs) * Bm';
end
zg = hg_lhs_normal(n, 1, rs);
lnS = sqrt(log(1 + dS^2)); lnG = sqrt(log(1 + dG^2));
Sf = exp(-0.5 * lnS^2 + lnS * Z); Gf = exp(-0.5 * lnG^2 + lnG * zg);
D = repmat(m(:)', n, 1) .* repmat(Gf, 1, N) .* Sf;
lim = cap * repmat(el.tp(:)', n, 1);
info = struct('modes', K, 'energy', en, 'capped', mean(D(:) > lim(:)), 'G', Gf);
D = min(D, lim);
end
