function X = hg_fe_imperfect(M, a, x0, w_pl, m_pl, w_col, w_side)
%HG_FE_IMPERFECT  Add initial geometric imperfections (all lengths mm).
%  Local plate:  w_pl * sin(m_pl*pi*(x-x0)/a) * sin(pi*s/b)       along plate normal
%  Column type:  w_col * sin(pi*(x-x0)/a) * taper(panel)          along panel normal (plate + stiffener)
%  Sideways:     w_side * sin(pi*(x-x0)/a) * (h/hw)                stiffener web, in-plane of panel
X = M.X; at = M.att; n2 = M.n2;
for j = 1:numel(M.xg)
    xr = M.xg(j) - x0;
    id = (j-1)*n2 + (1:n2);
    loc = w_pl * sin(m_pl*pi*xr/a) .* at.fpl;                     % scalar per 2-D node
    col = w_col * sin(pi*xr/a) .* at.panF .* (at.pan > 0);
    sid = w_side * sin(pi*xr/a);
    dyz = (loc ./ max(at.fpl, eps)) .* at.nrm .* (at.fpl > 0) ...  % nrm already scaled by fpl
        + col .* at.panN + sid .* at.wdir;
    X(id, 2:3) = X(id, 2:3) + dyz;
end
end
