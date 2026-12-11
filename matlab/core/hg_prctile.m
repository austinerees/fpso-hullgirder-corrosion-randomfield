function q = hg_prctile(x, p)
%HG_PRCTILE  Percentiles without the Statistics Toolbox (same interpolation as MATLAB prctile).
x = sort(x(:)); n = numel(x); q = interp1([0, ((1:n) - 0.5) / n * 100, 100], [x(1); x; x(end)]', p);
end
