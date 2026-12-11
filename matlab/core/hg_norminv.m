function x = hg_norminv(p)
%HG_NORMINV  Standard normal inverse CDF without toolboxes.
x = -sqrt(2) * erfcinv(2 * p);
end
