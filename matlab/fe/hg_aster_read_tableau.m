function T = hg_aster_read_tableau(f)
%HG_ASTER_READ_TABLEAU  Read a code_aster IMPR_TABLE file (FORMAT='TABLEAU') into a struct of columns.
% code_aster IMPR_TABLE FORMAT='TABLEAU': '#' comment lines, one header line, whitespace-separated rows
L = strtrim(strsplit(fileread(f), {'\r\n', '\n'})); L = L(~cellfun(@isempty, L) & ~strncmp(L, '#', 1));
H = strsplit(L{1}); R = cellfun(@strsplit, L(2:end), 'UniformOutput', false);
R = R(cellfun(@numel, R) == numel(H));                % repeated headers / ragged lines skipped
T = struct();
for c = 1:numel(H)
    col = cellfun(@(r) r{c}, R, 'UniformOutput', false); v = str2double(strrep(col, 'D', 'E'));
    nmc = matlab.lang.makeValidName(H{c});
    if all(isnan(v) == strcmp(col, '-')) && any(~isnan(v)), T.(nmc) = v(:); else, T.(nmc) = col(:); end
end
end

