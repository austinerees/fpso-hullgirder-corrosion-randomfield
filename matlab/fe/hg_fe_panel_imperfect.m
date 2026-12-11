function X = hg_fe_panel_imperfect(M, P, w_pl, m_pl, w_col, w_side)
%HG_FE_PANEL_IMPERFECT  Panel imperfections (x0 = frame at a/2):
%  plate  w_pl |sin(pi (y - s/2)/s)| sin(m pi x'/a)  (hungry-horse, crest at the symmetry edges)
%  column w_col sin(pi x'/a) on all nodes (z);  sideways w_side sin(pi x'/a) (z/hw) on web/flange (y).
X = M.X; a = P.a; s = P.s; xr = X(:,1) - a/2;
isPlate = abs(X(:,3)) < 1e-9;
X(:,3) = X(:,3) + isPlate .* (w_pl * abs(sin(pi*(X(:,2) - s/2)/s)) .* sin(m_pl*pi*xr/a));
X(:,3) = X(:,3) + w_col * sin(pi*xr/a);
X(:,2) = X(:,2) + (~isPlate) .* (w_side * sin(pi*xr/a) .* min(M.X(:,3)/P.hw, 1));
end
