function R = hg_rule_loads(S)
%HG_RULE_LOADS  IACS UR S11 rule vertical wave moments and UR S7 minimum still-water moments (N mm).
Lm = S.L/1e3; Bm = S.B/1e3; CB = S.CB;
Cw = 10.75 - ((300 - Lm)/100)^1.5;
Mwh = 190*Cw*Lm^2*Bm*CB*1e-3; Mws = 110*Cw*Lm^2*Bm*(CB+0.7)*1e-3; Mt = 175*Cw*Lm^2*Bm*(CB+0.7)*1e-3;
k = 1e6;
R = struct('Cw', Cw, 'Mw_hog', Mwh*k, 'Mw_sag', Mws*k, 'Msw_hog', (Mt - Mwh)*k, 'Msw_sag', (Mt - Mws)*k);
end
