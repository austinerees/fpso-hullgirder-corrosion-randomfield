function [sseg, info] = hg_fe_residual(M, eta, sy)
%HG_FE_RESIDUAL  Longitudinal welding residual stress per cross-section segment (Faulkner model):
%  tension block of width eta*t at each weld line (stiffener root, web-flange junction, plate-plate
%  corner) carrying sigma_Y, balanced by uniform compression in the rest of each plate field / web.
%  Blocks narrower than one element are smeared over the adjacent element (equal force).
%  Returns sseg (ns x 1, MPa, + tension) and info.ratio = max compressive stress / sigma_Y.
seg = M.seg; ns = size(seg,1); P2 = M.P2; n2 = size(P2,1);
lineGrp = M.segg;                                  % group index per segment
% weld nodes: nodes touched by segments of more than one group
inc = cell(n2,1); for k = 1:ns, inc{seg(k,1)}(end+1) = k; inc{seg(k,2)}(end+1) = k; end
weld = false(n2,1);
for i = 1:n2, weld(i) = numel(unique(lineGrp(inc{i}))) > 1; end
len = sqrt(sum((P2(seg(:,2),:) - P2(seg(:,1),:)).^2, 2)); t = M.tg(lineGrp);
% fields: connected components of segments sharing non-weld nodes
fld = zeros(ns,1); nf = 0;
for k = 1:ns
    if fld(k), continue; end
    nf = nf + 1; stack = k; fld(k) = nf;
    while ~isempty(stack)
        c = stack(end); stack(end) = [];
        for nd = seg(c,1:2)
            if weld(nd), continue; end
            for q = inc{nd}, if ~fld(q), fld(q) = nf; stack(end+1) = q; end, end %#ok<AGROW>
        end
    end
end
sseg = zeros(ns,1);
for f = 1:nf
    k = find(fld == f);
    isT = weld(seg(k,1)) | weld(seg(k,2));
    sT = min(sy, sy * eta * t(k) ./ len(k)) .* isT;   % smeared tension
    Ft = sum(sT .* len(k) .* t(k));
    Ac = sum(len(k(~isT)) .* t(k(~isT)));
    if Ac > 0
        sseg(k(isT)) = sT(isT); sseg(k(~isT)) = -Ft / Ac;
    end
end
info.ratio = -min(sseg) / sy; info.weld = weld; info.field = fld;
end
