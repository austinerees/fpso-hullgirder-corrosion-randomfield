function v = hg_aster_pick(T, cands)
%HG_ASTER_PICK  First numeric column of T whose name is in cands (NaN if none).
v = nan(size(T.INST));
for c = cands, if isfield(T, c{1}) && isnumeric(T.(c{1})), v = T.(c{1}); return; end, end
end
