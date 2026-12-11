function L = hg_line_model()
%HG_LINE_MODEL  Empty 2-D cross-section line model (to be extruded into a shell mesh).
%  Each line i: p1(i,:), p2(i,:) end points [y z] (mm), ndiv(i), t(i) thickness (mm),
%  grp{i} group name, kind(i): 1 plate field, 2 stiffener web, 3 flange, 4 other,
%  nrm(i,:) unit normal used for local plate imperfection, pan(i) panel id (column mode),
%  panN(i,:) panel normal, panS(i,:) [s_start s_end Btotal] panel coordinate for taper,
%  webdir(i,:) unit sideways direction for web tripping imperfection, h0(i) web root coordinate
L.p1 = zeros(0,2); L.p2 = zeros(0,2); L.ndiv = []; L.t = []; L.grp = {}; L.kind = [];
L.nrm = zeros(0,2); L.pan = []; L.panN = zeros(0,2); L.panS = zeros(0,3); L.webdir = zeros(0,2);
end
