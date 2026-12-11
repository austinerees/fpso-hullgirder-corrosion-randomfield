function F = hg_fe_read_frd(fname, wantStep)
%HG_FE_READ_FRD  CalculiX .frd (ASCII) reader for large files: nodes, shell elements and the DISP /
%  STRESS / PE results of one stored result set (index wantStep, default last).  Only the requested
%  blocks are parsed (fixed-width fields), so a 200 MB file needs roughly twice its size in memory.
fid = fopen(fname, 'r'); txt = fread(fid, Inf, '*char')'; fclose(fid);
F = struct('nodes', [], 'X', [], 'elem', [], 'U', [], 'S', [], 'PEEQ', [], 'steps', []);
% ---- nodes (block '    2C' ... ' -3')
b = block(txt, regexp(txt, '\n\s+2C', 'once'));
A = fixed(b, ' -1', 3, [10 12 12 12]); F.nodes = A(:,1); F.X = A(:,2:4);
% ---- elements (block '    3C'): '-1' header + '-2' node line
b = block(txt, regexp(txt, '\n\s+3C', 'once'));
r = b(strncmp(b, ' -2', 3)); E = zeros(numel(r), 4);
for k = 1:numel(r), v = sscanf(r{k}(4:end), '%d')'; E(k, :) = v(1:4); end
h = b(strncmp(b, ' -1', 3)); id = zeros(numel(h), 1);
for k = 1:numel(h), id(k) = sscanf(h{k}(4:end), '%d', 1); end
F.elem = [id E];
% ---- result sets (DISP, STRESS, PE per stored increment)
pD = regexp(txt, '\n -4  DISP', 'start'); F.steps = numel(pD);
if nargin < 2 || isempty(wantStep), wantStep = numel(pD); end
k = min(wantStep, numel(pD)); p1 = numel(txt); if k < numel(pD), p1 = pD(k+1); end
t = txt(pD(k)+1:p1); clear txt
F.U = res(t, 3);
pS = regexp(t, '\n -4  STRESS', 'start', 'once'); if ~isempty(pS), F.S = res(t(pS+1:end), 6); end
pP = regexp(t, '\n -4  PE', 'start', 'once');     if ~isempty(pP), F.PEEQ = res(t(pP+1:end), 1); end
end

function L = block(txt, p)
% lines from the header at p to the next ' -3'
e = strfind(txt(p+1:min(end, p+5e7)), sprintf('\n -3')); e = p + e(1);
L = strsplit(txt(p+1:e), newline);
end

function V = res(t, nc)
% one '-4' result block: lines ' -1' + node(10) + nc fields of 12 chars
e = strfind(t, sprintf('\n -3')); t = t(1:e(1));
V = fixed(strsplit(t, newline), ' -1', 3, [10 12*ones(1, nc)]);
end

function A = fixed(L, tag, skip, w)
% parse the fixed-width numeric fields of the lines starting with tag
L = L(strncmp(L, tag, numel(tag)));
n = skip + sum(w); C = char(L); if size(C, 2) < n, C(:, end+1:n) = ' '; end
c0 = skip; M = repmat(' ', size(C, 1), sum(w) + numel(w)); m0 = 0;
for j = 1:numel(w)
    M(:, m0+1:m0+w(j)) = C(:, c0+1:c0+w(j)); c0 = c0 + w(j); m0 = m0 + w(j) + 1;
end
A = reshape(sscanf(M', '%f'), numel(w), [])';
end
