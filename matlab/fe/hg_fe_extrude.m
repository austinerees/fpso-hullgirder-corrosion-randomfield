function M = hg_fe_extrude(L, xg)
%HG_FE_EXTRUDE  Extrude a cross-section line model along x (grid xg, mm) into 4-node shells.
%  Returns M.X (nn x 3), M.Q (ne x 4), M.eg (element group index), M.groups, M.tg (thickness per group),
%  per-2D-node attributes for imperfections, and node numbering helpers.
tol = 1e-6;
P2 = zeros(0,2); seg = zeros(0,3);  % 2-D nodes; segments [n1 n2 line]
att = struct('nrm',zeros(0,2),'fpl',zeros(0,1),'pan',zeros(0,1),'panN',zeros(0,2),'panF',zeros(0,1),'wdir',zeros(0,2),'wfac',zeros(0,1),'kind',zeros(0,1));
for i = 1:numel(L.t)
    n = L.ndiv(i); ids = zeros(n+1,1);
    for k = 0:n
        xi = k / n; p = L.p1(i,:) + xi * (L.p2(i,:) - L.p1(i,:));
        d = []; if ~isempty(P2), d = find(abs(P2(:,1)-p(1)) < tol & abs(P2(:,2)-p(2)) < tol, 1); end
        % attributes of this point on this line
        fpl = 0; wf = 0;
        if L.kind(i) == 1, fpl = sin(pi*xi); end
        if L.kind(i) == 2, wf = xi; end
        sloc = L.panS(i,1) + xi*(L.panS(i,2)-L.panS(i,1));
        panF = sin(pi * sloc / L.panS(i,3));
        if isempty(d)
            P2(end+1,:) = p; d = size(P2,1);
            att.nrm(d,:) = L.nrm(i,:)*fpl; att.fpl(d,1) = fpl; att.pan(d,1) = L.pan(i);
            att.panN(d,:) = L.panN(i,:); att.panF(d,1) = panF; att.wdir(d,:) = L.webdir(i,:)*wf; att.wfac(d,1) = wf;
            att.kind(d,1) = L.kind(i);
        else   % shared node: keep plate attributes, add web (zero at web root anyway)
            att.wdir(d,:) = att.wdir(d,:) + L.webdir(i,:)*wf;
            if L.kind(i) == 1 && att.kind(d) ~= 1, att.kind(d) = 1; att.panN(d,:) = L.panN(i,:); att.pan(d) = L.pan(i); att.panF(d) = panF; end
            if att.pan(d) ~= L.pan(i) && L.pan(i) > 0, att.panF(d) = 0; end   % corner shared by two panels
        end
        ids(k+1) = d;
    end
    for k = 1:n, seg(end+1,:) = [ids(k) ids(k+1) i]; end %#ok<AGROW>
end
n2 = size(P2,1); nx = numel(xg);
[gnames, ~, gidx] = unique(L.grp(:));
M.groups = gnames; M.tg = zeros(numel(gnames),1);
for g = 1:numel(gnames), M.tg(g) = L.t(find(gidx==g,1)); end
X = zeros(n2*nx, 3);
for j = 1:nx, X((j-1)*n2 + (1:n2), :) = [repmat(xg(j), n2, 1) P2]; end
ns = size(seg,1); Q = zeros(ns*(nx-1), 4); eg = zeros(ns*(nx-1),1); c = 0;
for j = 1:nx-1
    for k = 1:ns
        c = c + 1; a = seg(k,1); b = seg(k,2);
        Q(c,:) = [(j-1)*n2+a, (j-1)*n2+b, j*n2+b, j*n2+a]; eg(c) = gidx(seg(k,3));
    end
end
M.segg = gidx(seg(:,3)); M.X = X; M.Q = Q; M.eg = eg; M.P2 = P2; M.att = att; M.n2 = n2; M.xg = xg(:)'; M.seg = seg;
end
