function [L, P] = hg_section_panel(P, e)
%HG_SECTION_PANEL  Line model of a longitudinally stiffened panel: width 3s, stiffeners at s/2, 3s/2, 5s/2
%  (long edges at mid-field = symmetry lines).  P fields: s, t, hw, tw, bf, tf (mm).  Flange optional.
if nargin < 2, e = 75; end
L = hg_line_model(); s = P.s;
yb = [0 s/2 3*s/2 5*s/2 3*s];
for k = 1:4
    L = hg_line_add(L, [yb(k) 0], [yb(k+1) 0], max(2, round((yb(k+1)-yb(k))/e)), P.t, 'PLATE', 1);
end
nw = max(3, round(P.hw / e));
for k = 1:3
    y = yb(k+1);
    L = hg_line_add(L, [y 0], [y P.hw], nw, P.tw, 'WEB', 2);
    if P.bf > 0
        nf = max(1, round(P.bf / 2 / e));
        L = hg_line_add(L, [y P.hw], [y - P.bf/2 P.hw], nf, P.tf, 'FLANGE', 3);
        L = hg_line_add(L, [y P.hw], [y + P.bf/2 P.hw], nf, P.tf, 'FLANGE', 3);
    end
end
end
