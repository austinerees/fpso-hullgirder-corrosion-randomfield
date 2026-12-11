function sig = hg_les_csr(e, p)
%HG_LES_CSR  IACS CSR Pt 1 Ch 5 App 2 load-end-shortening curves (vectorised).
%  e : relative strain eps/eps_Y (compression > 0), any size; p: struct of equally sized arrays
%  kind (0 stiffener, 1 transversely framed plate, 2 hard corner), stype (0 flat bar, 1 flanged),
%  E, sy, s, tp, hw, tw, bf, tf, l, lp, sET (elastic tripping stress).  Returns signed stress (MPa),
%  compression positive; tension elastic-perfectly plastic.
sig = zeros(size(e));
ten = e < 0;
sig(ten) = -p.sy(ten) .* min(-e(ten), 1);
c = e > 0;
if ~any(c(:)), return; end
f = @(x) x(c);
ee = f(e); kind = f(p.kind); stype = f(p.stype); E = f(p.E); sy = f(p.sy); s = f(p.s); tp = f(p.tp);
hw = f(p.hw); tw = f(p.tw); bf = f(p.bf); tf = f(p.tf); l = f(p.l); lp = f(p.lp); sET = f(p.sET);
phi = min(ee, 1);
beta = s ./ tp .* sqrt(ee .* sy ./ E);
cpf = ones(size(ee)); m = beta > 1.25; cpf(m) = 2.25 ./ beta(m) - 1.25 ./ beta(m).^2;
out = phi .* sy;                                   % hard corner (kind 2) default
% transversely framed plate (kind 1)
k1 = kind == 1;
r = s(k1) ./ lp(k1);
v = r .* cpf(k1) + 0.1 * (1 - r) .* (1 + 1 ./ beta(k1).^2).^2;
out(k1) = phi(k1) .* sy(k1) .* min(v, 1);
% stiffener elements (kind 0)
k0 = kind == 0;
if any(k0)
    e0 = ee(k0); ph = phi(k0); sy0 = sy(k0); E0 = E(k0); s0 = s(k0); tp0 = tp(k0); hw0 = hw(k0); tw0 = tw(k0);
    bf0 = bf(k0); tf0 = tf(k0); l0 = l(k0); b0 = beta(k0); cp0 = cpf(k0); st0 = stype(k0); sET0 = sET(k0);
    As = hw0 .* tw0 + bf0 .* tf0; Ap = s0 .* tp0;
    bE1 = s0; mm = b0 > 1; bE1(mm) = s0(mm) ./ b0(mm);
    bE = s0 .* cp0; sCP = sy0 .* cp0;
    % Euler stress of stiffener with effective plating bE1
    Apl = bE1 .* tp0; Aw = hw0 .* tw0; Af = bf0 .* tf0; A = Apl + Aw + Af;
    zp = 0.5 * tp0; zw = tp0 + 0.5 * hw0; zf = tp0 + hw0 + 0.5 * tf0;
    zc = (Apl .* zp + Aw .* zw + Af .* zf) ./ A;
    I = bE1 .* tp0.^3 / 12 + Apl .* (zp - zc).^2 + tw0 .* hw0.^3 / 12 + Aw .* (zw - zc).^2 + bf0 .* tf0.^3 / 12 + Af .* (zf - zc).^2;
    sE1 = pi^2 * E0 .* I ./ (A .* l0.^2);
    s1 = ph .* jo(sE1, sy0, e0) .* (As + bE .* tp0) ./ (As + Ap);
    s2 = ph .* (As .* jo(sET0, sy0, e0) + Ap .* sCP) ./ (As + Ap);
    bw = hw0 ./ tw0 .* sqrt(e0 .* sy0 ./ E0);
    hwe = hw0; mw = bw > 1.25; hwe(mw) = hw0(mw) .* (2.25 ./ bw(mw) - 1.25 ./ bw(mw).^2);
    s3f = ph .* sy0 .* (bE .* tp0 + hwe .* tw0 + bf0 .* tf0) ./ (Ap + hw0 .* tw0 + bf0 .* tf0);
    sE4 = 160000 * (E0 / 206000) .* (tw0 ./ hw0).^2;
    s3b = ph .* (As .* jo(sE4, sy0, e0) + Ap .* sCP) ./ (As + Ap);
    s3 = s3f; s3(st0 == 0) = s3b(st0 == 0);
    out(k0) = min(min(min(s1, s2), s3), ph .* sy0);
end
sig(c) = out;
end

function sc = jo(sE, sy, e)
sc = sy .* (1 - sy .* e ./ (4 * sE));
m = sE <= 0.5 * sy .* e;
sc(m) = sE(m) ./ e(m);
end
