function s = hg_seed(varargin)
%HG_SEED  Deterministic integer seed from case labels.
txt = strjoin(cellfun(@num2str_, varargin, 'UniformOutput', false), '|');
s = mod(sum((1:numel(txt)) .* double(txt)), 2147483646) + 1;
end
function c = num2str_(v), if ischar(v), c = v; else, c = sprintf('%g', v); end, end
