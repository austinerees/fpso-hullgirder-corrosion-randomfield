function T = hg_fe_read_ccx_dat(fname, X, q0, q1, z0)
%HG_FE_READ_CCX_DAT  End rotations (dof 2 of the auxiliary end nodes) and bending moments
%  M = sum_i Fx_i (z_i - z0) from the reaction forces of the END0 / END1 section nodes (N mm).
txt = fileread(fname); lines = regexp(txt, '\r?\n', 'split');
T = struct('time', [], 'th0', [], 'th1', [], 'M0', [], 'M1', [], 'N1', []);
blk = ''; acc = [0 0]; th0 = NaN; th1 = NaN; t = NaN; m0 = NaN;
for k = 1:numel(lines)
    s = strtrim(lines{k});
    if isempty(s), continue; end
    isHdr = strncmp(s, 'displacements', 13) || strncmp(s, 'forces', 6) || strncmp(s, 'S T E P', 7) || strncmp(s, 'INCREMENT', 9);
    if isHdr
        if strcmp(blk, 'F0'), m0 = acc(1); end
        if strcmp(blk, 'F1')
            T.time(end+1) = t; T.th0(end+1) = th0; T.th1(end+1) = th1; T.M1(end+1) = acc(1); T.N1(end+1) = acc(2); T.M0(end+1) = NaN;
        end
        acc = [0 0];
        if strncmp(s, 'displacements', 13), blk = 'U'; t = sscanf(regexprep(s, '.*time', ''), '%f');
        elseif ~isempty(strfind(s, 'set END1')), blk = 'F1';
        elseif ~isempty(strfind(s, 'set END0')), blk = 'F0';
        else, blk = ''; end
        continue
    end
    v = sscanf(s, '%f');
    if numel(v) ~= 4, continue; end
    switch blk
        case 'U'
            if v(1) == q0, th0 = v(3); elseif v(1) == q1, th1 = v(3); end
        case {'F0', 'F1'}
            if v(1) <= size(X,1), acc = acc + [v(2) * (X(v(1),3) - z0), v(2)]; end
    end
end
if strcmp(blk, 'F1'), T.time(end+1) = t; T.th0(end+1) = th0; T.th1(end+1) = th1; T.M1(end+1) = acc(1); T.N1(end+1) = acc(2); T.M0(end+1) = NaN; end
if strcmp(blk, 'F0') && ~isempty(T.M0), T.M0(end) = acc(1); end
end
