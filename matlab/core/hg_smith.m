function [Mu, Ku, Cv] = hg_smith(S, D, mode, T, opt)
%HG_SMITH  Smith incremental-iterative ultimate vertical bending moment (N mm), vectorised over
%  realisations.  D: R x N thickness reductions (mm); mode 'sag' (deck in compression) or 'hog';
%  T: LES table from hg_les_table.  opt: nstep (80), dk (0.05 x yield curvature), chunk (100), curve (false).
if nargin < 5, opt = struct(); end
nstep = getf(opt, 'nstep', 80); dk = getf(opt, 'dk', 0.05); chunk = getf(opt, 'chunk', 100); wantC = getf(opt, 'curve', false);
el = S.el; N = numel(el.z); z = el.z(:)'; epsY = (el.sy(:) ./ el.E(:))';
if isempty(D), D = zeros(1, N); end
R = size(D, 1); sgn = 1; if strcmp(mode, 'hog'), sgn = -1; end
A0 = el.b .* el.tp + el.hw .* el.tw + el.bf .* el.tf; zna0 = sum(A0 .* el.z) / sum(A0);
kY = min(el.sy) / (el.E(1) * max(abs(el.z - zna0)));
Mu = zeros(R, 1); Ku = zeros(R, 1); Cv = struct('k', [], 'M', []);
ne = numel(T.e); nr = numel(T.r); Tm = reshape(T.S, N * nr, ne);
for c0 = 1:chunk:R
    rr = c0:min(R, c0 + chunk - 1); Rc = numel(rr); Dc = D(rr, :);
    tp = repmat(el.tp(:)', Rc, 1); tw = repmat(el.tw(:)', Rc, 1); tf = repmat(el.tf(:)', Rc, 1);
    tpn = max(tp - Dc, 0.2 * tp); twn = (tw > 0) .* max(tw - Dc, 0.2 * tw); tfn = (tf > 0) .* max(tf - Dc, 0.2 * tf);
    A = repmat(el.b(:)', Rc, 1) .* tpn + repmat(el.hw(:)', Rc, 1) .* twn + repmat(el.bf(:)', Rc, 1) .* tfn;
    sy = repmat(el.sy(:)', Rc, 1);
    r = min(Dc ./ tp, T.r(end) - 1e-9) / T.dr; k0 = floor(r); w = r - k0;
    rows = repmat(1:N, Rc, 1) + N * k0;               % row of Tm for lower r node
    Cc = (1 - w(:)) .* Tm(rows(:), :) + w(:) .* Tm(rows(:) + N, :);   % (Rc*N) x ne curves
    nrow = Rc * N;
    zna = repmat(sum(A .* repmat(z, Rc, 1), 2) ./ sum(A, 2), 1, 1);
    Mmax = -inf(Rc, 1); kmax = zeros(Rc, 1); zmax = zna;
    if wantC, Cv.k = zeros(nstep, 1); Cv.M = zeros(nstep, Rc); end
    for s = 1:nstep
        kap = s * dk * kY;
        zna = solve_na(zna, kap);
        M = moment(zna, kap);
        up = M > Mmax; Mmax(up) = M(up); kmax(up) = kap; zmax(up) = zna(up);
        if wantC, Cv.k(s) = kap; Cv.M(s, :) = M'; end
        if ~wantC && all(M < 0.85 * Mmax), break; end
    end
    % golden-section refinement around the discrete peak (per realisation)
    a = max(kmax - dk * kY, 1e-12); b = kmax + dk * kY; g = (sqrt(5) - 1) / 2;
    x1 = b - g * (b - a); x2 = a + g * (b - a);
    z1 = solve_na(zmax, x1); f1 = moment(z1, x1); z2 = solve_na(zmax, x2); f2 = moment(z2, x2);
    for it = 1:14
        L1 = f1 > f2;
        b(L1) = x2(L1); x2(L1) = x1(L1); f2(L1) = f1(L1); a(~L1) = x1(~L1); x1(~L1) = x2(~L1); f1(~L1) = f2(~L1);
        xn = x1; xn(L1) = b(L1) - g * (b(L1) - a(L1)); xn(~L1) = a(~L1) + g * (b(~L1) - a(~L1));
        zn = solve_na(zmax, xn); fn = moment(zn, xn);
        x1(L1) = xn(L1); f1(L1) = fn(L1); x2(~L1) = xn(~L1); f2(~L1) = fn(~L1);
    end
    best = max(max(f1, f2), Mmax);
    kb = x1; kb(f2 > f1) = x2(f2 > f1); kb(Mmax >= best) = kmax(Mmax >= best);
    Mu(rr) = best; Ku(rr) = kb;
end

    function sig = stress(zna, kap)
        e = sgn * repmat(kap(:), 1, N) .* (repmat(z, Rc, 1) - repmat(zna(:), 1, N)) ./ repmat(epsY, Rc, 1);
        sig = zeros(Rc, N);
        tn = e < 0; sig(tn) = -sy(tn) .* min(-e(tn), 1);
        cm = e > 0;
        if any(cm(:))
            ec = min(e(cm), T.e(end)) / T.de; je = min(floor(ec), ne - 2); we = ec - je;
            idx = find(cm); li = idx + nrow * je;
            sig(cm) = sy(cm) .* ((1 - we) .* Cc(li) + we .* Cc(li + nrow));
        end
    end
    function F = force(zna, kap)
        F = sum(stress(zna, kap) .* A, 2);
    end
    function M = moment(zna, kap)
        sig = stress(zna, kap);
        M = sgn * sum(sig .* A .* (repmat(z, Rc, 1) - repmat(zna(:), 1, N)), 2);
    end
    function zm = solve_na(z0, kap)
        if isscalar(kap), kap = kap * ones(Rc, 1); end
        d = 200 * ones(Rc, 1); lo = z0 - d; hi = z0 + d;
        Fl = force(lo, kap); Fh = force(hi, kap);
        for ex = 1:40
            bad = Fl .* Fh > 0; if ~any(bad), break; end
            d(bad) = 2 * d(bad); lo(bad) = z0(bad) - d(bad); hi(bad) = z0(bad) + d(bad);
            Fl(bad) = force_sub(lo, kap, bad); Fh(bad) = force_sub(hi, kap, bad);
        end
        side = zeros(Rc, 1); zm = 0.5 * (lo + hi);
        for itr = 1:80
            zm = (lo .* Fh - hi .* Fl) ./ (Fh - Fl); zm(Fh == Fl) = 0.5 * (lo(Fh == Fl) + hi(Fh == Fl));
            Fm = force(zm, kap);
            done = abs(hi - lo) < 0.05 | Fm == 0;
            if all(done), break; end
            m1 = Fm .* Fh > 0 & ~done; m2 = ~m1 & ~done;
            hi(m1) = zm(m1); Fh(m1) = Fm(m1); Fl(m1 & side == -1) = 0.5 * Fl(m1 & side == -1); side(m1) = -1;
            lo(m2) = zm(m2); Fl(m2) = Fm(m2); Fh(m2 & side == 1) = 0.5 * Fh(m2 & side == 1); side(m2) = 1;
        end
    end
    function F = force_sub(zz, kap, msk)
        Fa = force(zz, kap); F = Fa(msk);
    end
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
