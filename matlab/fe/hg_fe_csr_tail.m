function s = hg_fe_csr_tail(name, d, e0, s0, smax, e)
%HG_FE_CSR_TAIL
% Post-collapse continuation of an FE curve whose run stopped (no arc-length in CalculiX) after the
% peak: follow the CSR unloading branch of the same panel and corrosion, entered at the point where the
% CSR curve has lost the same fraction of its peak as the FE curve (s0/smax), and scaled to s0.
persistent TT
if isempty(TT), TT = struct(); end
if ~isfield(TT, name)
    if strcmp(name, 'mst3'), Sx = hg_mst3_section(); i = 1; else
        Sx = hg_fpso_section(); g = struct('deck', 'deck_cargo', 'bottom', 'bottom', 'innerbot', 'innerbot');
        i = find(strcmp(Sx.el.grp, g.(name)) & Sx.el.kind == 0, 1); end
    T = hg_les_table(Sx.el); TT.(name) = struct('e', T.e, 'S', squeeze(T.S(i, :, :)), 'r', T.r, 'tp', Sx.el.tp(i));
end
T = TT.(name); r = min(d / T.tp, T.r(end)); c = interp1(T.r, T.S, r)';      % CSR curve at this d
[cp, ip] = max(c); j = find(c(ip:end) <= cp * s0 / smax, 1); if isempty(j), j = numel(c) - ip + 1; end
es = T.e(ip + j - 1);                                                   % entry point on the CSR branch
s = s0 * interp1(T.e, c, min(es + (e - e0), T.e(end)), 'linear') / c(ip + j - 1);
end
