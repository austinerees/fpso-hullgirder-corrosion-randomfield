function L = hg_line_add(L, p1, p2, ndiv, t, grp, kind, nrm, pan, panN, panS, webdir)
%HG_LINE_ADD  Append one straight line (shell strip) to a cross-section line model.
k = numel(L.t) + 1;
L.p1(k,:) = p1; L.p2(k,:) = p2; L.ndiv(k) = ndiv; L.t(k) = t; L.grp{k} = grp; L.kind(k) = kind;
if nargin < 8 || isempty(nrm), nrm = [0 0]; end
if nargin < 9 || isempty(pan), pan = 0; end
if nargin < 10 || isempty(panN), panN = [0 0]; end
if nargin < 11 || isempty(panS), panS = [0 0 1]; end
if nargin < 12 || isempty(webdir), webdir = [0 0]; end
L.nrm(k,:) = nrm; L.pan(k) = pan; L.panN(k,:) = panN; L.panS(k,:) = panS; L.webdir(k,:) = webdir;
end
