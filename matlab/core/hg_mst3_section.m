function S = hg_mst3_section()
%HG_MST3_SECTION  Smith discretisation of Nishihara's MST-3 box girder (12 flat-bar stiffener elements
%  of one 180 mm plate field each, four hard corners of half a field from each adjoining plate).
B = 720; D = 720; s = 180; t = 3.05; hw = 50; tw = 3.05; l = 540; sy = 278; E = 206000;
el = struct('kind', [], 'stype', [], 'E', [], 'sy', [], 'b', [], 'tp', [], 'hw', [], 'tw', [], 'bf', [], ...
            'tf', [], 'l', [], 'lp', [], 's', [], 'z', [], 'y', [], 'tag', {{}}, 'grp', {{}});
add = @(el, kind, b, hwv, twv, z, y, tag) local_add(el, kind, b, s, t, hwv, twv, l, sy, E, z, y, tag);
for zz = [D 0], for j = 1:3, el = add(el, 0, s, hw, tw, zz, -B/2 + s*j, 'flange'); end, end
for yy = [-B/2 B/2], for j = 1:3, el = add(el, 0, s, hw, tw, s*j, yy, 'side'); end, end
for zz = [0 D], for yy = [-B/2 B/2], el = add(el, 2, s, 0, 0, zz, yy, 'corner'); end, end
f = fieldnames(el); for k = 1:numel(f), if isnumeric(el.(f{k})), el.(f{k}) = el.(f{k})(:); end, end
el.tag = el.tag(:); el.grp = el.tag; el.tc = zeros(numel(el.z),1);
S = struct('el', el, 'N', numel(el.z), 'B', B, 'D', D, 'Mu_test', 5.88e8, 'Mu_FE_lit', 5.74e8);
end

function el = local_add(el, kind, b, s, t, hw, tw, l, sy, E, z, y, tag)
el.kind(end+1) = kind; el.stype(end+1) = 0; el.E(end+1) = E; el.sy(end+1) = sy; el.b(end+1) = b; el.s(end+1) = s;
el.tp(end+1) = t; el.hw(end+1) = hw; el.tw(end+1) = tw; el.bf(end+1) = 0; el.tf(end+1) = 0; el.l(end+1) = l;
el.lp(end+1) = l; el.z(end+1) = z; el.y(end+1) = y; el.tag{end+1} = tag;
end
