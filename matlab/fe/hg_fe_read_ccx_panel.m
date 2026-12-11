function T = hg_fe_read_ccx_panel(fname, m1)
%HG_FE_READ_CCX_PANEL  End shortening (master node u_x) and total axial reaction from a panel .dat.
txt = fileread(fname); lines = regexp(txt, '\r?\n', 'split');
T = struct('u', [], 'F', []); blk = ''; uc = NaN;
for k = 1:numel(lines)
    s = strtrim(lines{k}); if isempty(s), continue; end
    if strncmp(s, 'displacements', 13), blk = 'U'; continue; end
    if strncmp(s, 'total force', 11) || strncmp(s, 'forces', 6), blk = 'F'; continue; end
    v = sscanf(s, '%f');
    if blk == 'U' && numel(v) == 4 && v(1) == m1, uc = v(2); end
    if blk == 'F' && numel(v) == 3, T.u(end+1) = uc; T.F(end+1) = v(1); blk = ''; end
end
end
