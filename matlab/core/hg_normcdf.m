function p = hg_normcdf(x)
%HG_NORMCDF  Standard normal CDF without toolboxes.
p = 0.5 * erfc(-x / sqrt(2));
end
