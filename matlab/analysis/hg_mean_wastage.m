function m = hg_mean_wastage(S, basis, level)
%HG_MEAN_WASTAGE  Element mean wastage (mm): rule-referenced 'A' (level x tc), gross-referenced 'B'
%  (level x tp) or service age 'age' (linear after Tc = 7.5 y, equal to tc at 25 y).
switch basis
    case 'A', m = level * S.el.tc;
    case 'B', m = level * S.el.tp;
    case 'age', m = S.el.tc * max(0, level - 7.5) / (25 - 7.5);
end
end
