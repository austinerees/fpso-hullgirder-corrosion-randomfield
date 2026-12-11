function sET = hg_sigma_ET(E, s, tp, hw, tw, bf, tf, l, stype, kp)
%HG_SIGMA_ET  Elastic torsional (tripping) buckling stress, IACS UR S11 form, rotational restraint kp.
if nargin < 10, kp = 0.1; end
Ip = hw.^3 .* tw / 3 + (stype == 1) .* hw.^2 .* bf .* tf;
It = hw .* tw.^3 / 3 .* (1 - 0.63 * tw ./ hw) + (stype == 1) .* bf .* tf.^3 / 3 .* (1 - 0.63 * tf ./ max(bf, eps));
Iw = (stype == 0) .* hw.^3 .* tw.^3 / 36 + (stype == 1) .* tf .* bf.^3 .* hw.^2 / 12;
C = kp * E .* tp.^3 ./ (3 * s) ./ (1 + 1.33 * kp * hw .* tp.^3 ./ (s .* tw.^3));
K = C .* l.^4 ./ (pi^4 * E .* Iw);
m = (1:59)';
best = min(m.^2 + K(:)' ./ m.^2, [], 1); best = reshape(best, size(K));
sET = (pi^2 * E .* Iw ./ l.^2 .* best + 0.385 * E .* It) ./ Ip;
sET(hw == 0) = 0;
end
