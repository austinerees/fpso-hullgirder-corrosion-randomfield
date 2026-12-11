function c = hg_cmap(n, kind)
%HG_CMAP  Colormaps: sequential (parula in MATLAB, viridis in GNU Octave) or diverging blue-white-red.
if nargin < 1, n = 64; end
if nargin < 2, kind = 'seq'; end
if strcmp(kind, 'div')
    t = linspace(-1, 1, n)'; b = [0.17 0.35 0.65]; r = [0.70 0.13 0.13]; w = [1 1 1];
    c = (t < 0) .* ((1 + t) * w + (-t) * b) + (t >= 0) .* ((1 - t) * w + t * r);
elseif exist('OCTAVE_VERSION', 'builtin'), c = viridis(n);
else, c = parula(n);
end
end
