function run_checks()
%RUN_CHECKS  Verification of the MATLAB Smith solver and sampling: plastic limit, elastic slope,
%  zero wastage, Lc -> Inf vs uniform deduction, discretisation, table interpolation vs direct CSR
%  formulas, KL energy, MC convergence (6000 samples).  -> results/checks.mat
here = fileparts(fileparts(mfilename('fullpath')));
S = hg_fpso_section(); T = hg_les_table(S.el); el = S.el; C = struct();
% plastic limit: all elements elastic-perfectly plastic
Sp = S; Sp.el.kind(:) = 2; Tp = hg_les_table(Sp.el);
A = el.b .* el.tp + el.hw .* el.tw + el.bf .* el.tf; F = A .* el.sy;
fz = @(zz) sum(F .* sign(el.z - zz)); zp = fzero(fz, [min(el.z) + 1, max(el.z) - 1]);
Mp = sum(F .* abs(el.z - zp));
C.Mp = Mp; C.Mu_EP = hg_smith(Sp, [], 'sag', Tp, struct('nstep', 400)); C.err_Mp = C.Mu_EP / Mp - 1;
% elastic slope
zna = sum(A .* el.z) / sum(A); I = sum(A .* (el.z - zna).^2);
[~, ~, Cv] = hg_smith(S, [], 'sag', T, struct('curve', true, 'nstep', 3, 'dk', 0.01));
C.EIk = Cv.M(1) / (el.E(1) * I * Cv.k(1));
% intact, zero wastage and Lc -> Inf equivalence
for mode = {'sag', 'hog'}
    m = mode{1}; M0 = hg_smith(S, [], m, T);
    D0 = hg_wastage(S, 0 * el.tc, 0.5, 50, 11, 0.3, 0.4); Mz = hg_smith(S, D0, m, T);
    [Di, ~] = hg_wastage(S, el.tc, Inf, 20, 12, 0.0, 0.5); Mi = hg_smith(S, Di, m, T);
    Mun = zeros(20, 1); for r = 1:20, Mun(r) = hg_smith(S, Di(r, :), m, T); end
    C.(m) = struct('intact', M0, 'zero_err', max(abs(Mz / M0 - 1)), 'inf_vs_uniform', max(abs(Mi ./ Mun - 1)), ...
        'csr_net', hg_smith(S, 0.5 * el.tc', m, T));
end
% table interpolation vs direct CSR formulas (random states)
rs = hg_rng(3); r = rand(200, 1) * 0.55; e = rand(200, 1) * 3; i = randi(S.N, 200, 1);
if ~isempty(rs), r = rand(rs, 200, 1) * 0.55; e = rand(rs, 200, 1) * 3; i = randi(rs, S.N, 200, 1); end
p = hg_elem_props(subel(el, i), r .* el.tp(i)); p2 = struct(); f = fieldnames(p); for k = 1:numel(f), p2.(f{k}) = p.(f{k})(:); end
sd = hg_les_csr(e, p2) ./ el.sy(i);
st = zeros(200, 1);
for k = 1:200
    st(k) = interp2(T.e, T.r, squeeze(T.S(i(k), :, :)), e(k), r(k));
end
C.table_maxerr = max(abs(st - sd));
% discretisation
disc = [];
for ns = [1 2 4 8 16]
    S2 = hg_fpso_section(ns, max(2, ns)); T2 = hg_les_table(S2.el);
    disc(end+1, :) = [ns, S2.N, hg_smith(S2, [], 'sag', T2), hg_smith(S2, [], 'hog', T2)]; %#ok<AGROW>
end
C.disc = disc;
% KL energy table
kl = [];
for Lc = [0.5 1 2 5 10]
    [~, K1, e1] = hg_kl_basis(el.y, el.z, Lc, 'exp'); [~, K2, e2] = hg_kl_basis(el.y, el.z, Lc, 'sqexp');
    kl(end+1, :) = [Lc K1 e1 K2 e2]; %#ok<AGROW>
end
C.kl = kl;
% Monte Carlo convergence (6000 realisations, 25 y)
conv = struct();
for Lc = [2 Inf]
    D = hg_wastage(S, el.tc, Lc, 6000, 2026, 0.3, 0.4);
    Ms = hg_smith(S, D, 'sag', T); Mh = hg_smith(S, D, 'hog', T);
    conv.(sprintf('L%s', strrep(num2str(Lc), 'Inf', 'inf'))) = struct('sag', Ms, 'hog', Mh);
end
C.conv = conv;
save('-mat', fullfile(here, 'results', 'checks.mat'), 'C');
fprintf('Mp err %.4f %%, EI slope %.4f, table max err %.2e, zero-wastage err %.1e, Lc->inf err %.1e\n', ...
    100 * C.err_Mp, C.EIk, C.table_maxerr, C.sag.zero_err, C.sag.inf_vs_uniform);
end
function s = subel(el, idx)
f = fieldnames(el); s = struct(); for k = 1:numel(f), s.(f{k}) = el.(f{k})(idx); end
end
