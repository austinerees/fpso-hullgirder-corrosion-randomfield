function out = hg_reliability(Mu, Msw_perm, Mw_rule, f_env, opt)
%HG_RELIABILITY  Annual hull-girder reliability, g = Xu Xys Mu - Xsw Msw - Xw Xnl Mw.
%  Stochastic model after Parunov et al. (2024); Mu: kernel-smoothed empirical distribution of the
%  Monte Carlo samples; Mw: annual Gumbel from exponential long-term distribution anchored at the
%  rule value (1e-8 per cycle, Tz = 8 s).  Design point by FORM (iHL-RF), Pf by importance sampling.
if nargin < 5, opt = struct(); end
nIS = 2e5; if isfield(opt, 'nIS'), nIS = opt.nIS; end
seed = 5; if isfield(opt, 'seed'), seed = opt.seed; end
Tz = 8; n = 365.25 * 24 * 3600 / Tz; q = f_env * Mw_rule / log(1e8); u = q * log(n);
kd = kde_build(Mu(:));
s_ln = sqrt(log(1 + 0.06^2)); m_ln = log(1.10) - 0.5 * s_ln^2;
X = @(U) [1 + 0.10 * U(:,1), exp(m_ln + s_ln * U(:,2)), kde_ppf(kd, U(:,3)), 1 + 0.10 * U(:,4), ...
          0.7 * Msw_perm * (1 + 0.20 * U(:,5)), 1 + 0.10 * U(:,6), 1 + 0.10 * U(:,7), u - q * log(-log(hg_normcdf(U(:,8))))];
gfun = @(x) x(:,1) .* x(:,2) .* x(:,3) - x(:,4) .* x(:,5) - x(:,6) .* x(:,7) .* x(:,8);
gU = @(U) gfun(X(U));
% ---------- FORM: improved HL-RF with Armijo line search ----------
nv = 8; Uv = zeros(1, nv); g0 = abs(gU(Uv));
for it = 1:200
    gv = gU(Uv); h = 1e-4; Gr = zeros(1, nv);
    for k = 1:nv, e = zeros(1, nv); e(k) = h; Gr(k) = (gU(Uv + e) - gU(Uv - e)) / (2*h); end
    Un = (Gr * Uv' - gv) / (Gr * Gr') * Gr; dU = Un - Uv;
    c = 10 * norm(Uv) / max(norm(Gr), 1e-30) + 10;
    mer = @(V) 0.5 * (V * V') + c * abs(gU(V));
    lam = 1; m0 = mer(Uv);
    while lam > 1e-4 && mer(Uv + lam * dU) > m0, lam = lam / 2; end
    Unew = Uv + lam * dU;
    if norm(Unew - Uv) < 1e-7 * max(1, norm(Uv)) && abs(gU(Unew)) / g0 < 1e-6, Uv = Unew; break; end
    Uv = Unew;
end
betaF = norm(Uv) * sign(gU(zeros(1, nv)));
alpha = -Uv / norm(Uv);
% ---------- importance sampling around the design point ----------
rs = hg_rng(seed); W = zeros(nIS, nv);
for k = 1:nv, if isempty(rs), W(:,k) = randn(nIS, 1); else, W(:,k) = randn(rs, nIS, 1); end, end
U = W + Uv;
w = exp(-0.5 * sum(U.^2, 2) + 0.5 * sum(W.^2, 2));
I = (gU(U) <= 0) .* w; pf = mean(I); cov = std(I) / (sqrt(nIS) * pf);
out = struct('beta_form', betaF, 'pf', pf, 'beta', -hg_norminv(pf), 'is_cov', cov, 'alpha', alpha, 'ustar', Uv);
end

function kd = kde_build(x)
n = numel(x); sd = std(x); iq = diff(prctile_(x, [25 75]));
h = 0.9 * min(sd, iq / 1.34) * n^(-0.2);
g = linspace(min(x) - 8*h, max(x) + 8*h, 4000)';
F = zeros(size(g));
for k = 1:numel(g), F(k) = mean(hg_normcdf((g(k) - x) / h)); end
F = cummax_(F); uu = hg_norminv(min(max(F, 1e-300), 1 - 1e-16));
ok = [true; diff(uu) > 1e-12] & isfinite(uu);
kd = struct('g', g(ok), 'u', uu(ok));
end

function v = kde_ppf(kd, u)
v = interp1(kd.u, kd.g, u, 'pchip', 'extrap');
end

function q = prctile_(x, p)
x = sort(x(:)); n = numel(x); q = hg_prctile(x, p);
end

function y = cummax_(x)
y = x; for k = 2:numel(x), y(k) = max(y(k), y(k-1)); end
end
