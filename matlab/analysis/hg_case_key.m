function key = hg_case_key(c)
%HG_CASE_KEY  File key of a Monte Carlo case.
L = c.Lc; if isinf(L), Ls = 'inf'; else, Ls = sprintf('%g', L); end
key = sprintf('%s_%s_%s_%g_Lc%s', c.les, c.block, c.basis, c.level, Ls);
key = strrep(key, '.', 'p');
end
