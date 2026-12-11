function p = hg_elem_props(el, d, tminf)
%HG_ELEM_PROPS  Element LES parameters after a thickness reduction d (vector N x 1 or matrix R x N),
%  applied to plate, web and flange with a floor of tminf times the as-built thickness.
if nargin < 3, tminf = 0.2; end
if isvector(d), d = d(:)'; end
R = size(d,1); rep = @(v) repmat(v(:)', R, 1);
p.kind = rep(el.kind); p.stype = rep(el.stype); p.E = rep(el.E); p.sy = rep(el.sy); p.s = rep(el.s);
p.hw = rep(el.hw); p.bf = rep(el.bf); p.l = rep(el.l); p.lp = rep(el.lp); p.b = rep(el.b);
tp0 = rep(el.tp); tw0 = rep(el.tw); tf0 = rep(el.tf);
p.tp = max(tp0 - d, tminf * tp0);
p.tw = (tw0 > 0) .* max(tw0 - d, tminf * tw0);
p.tf = (tf0 > 0) .* max(tf0 - d, tminf * tf0);
p.A = p.b .* p.tp + p.hw .* p.tw + p.bf .* p.tf;
p.sET = zeros(size(p.tp)); k = p.kind == 0;
p.sET(k) = hg_sigma_ET(p.E(k), p.s(k), p.tp(k), p.hw(k), p.tw(k), p.bf(k), p.tf(k), p.l(k), p.stype(k));
end
