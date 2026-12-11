function S = hg_fpso_section(nstrip, nbilge)
%HG_FPSO_SECTION  Representative (author-defined) Suezmax-size converted FPSO midship section for
%  Smith's method (port of hgrf/fpso.py).  Units mm, MPa.  Element kinds: 0 stiffener+plate,
%  1 transversely framed plate strip, 2 hard corner / elasto-plastic.  stype: 0 flat bar, 1 flanged.
if nargin < 1, nstrip = 4; end
if nargin < 2, nbilge = 4; end
E = 206000; AH32 = 315; AH36 = 355;
S.L = 264e3; S.B = 48e3; S.D = 23.2e3; S.CB = 0.84; HDB = 2600; WDS = 2400; RB = 2400; FR = 4800;
G = struct();
G.deck_wing  = struct('t', 22.0, 'st', [1 450 12 150 22], 'sy', AH36, 'sp', 900, 'tc', 3.5);
G.deck_cargo = struct('t', 22.0, 'st', [1 450 12 150 22], 'sy', AH36, 'sp', 900, 'tc', 2.5);
G.bottom     = struct('t', 19.5, 'st', [1 450 12 150 20], 'sy', AH36, 'sp', 900, 'tc', 2.7);
G.innerbot   = struct('t', 18.0, 'st', [1 350 11 125 16], 'sy', AH36, 'sp', 900, 'tc', 2.7);
G.side       = struct('t', 17.5, 'st', [1 350 11 100 16], 'sy', AH32, 'sp', 850, 'tc', 2.7);
G.innerside  = struct('t', 16.0, 'st', [1 300 11 100 15], 'sy', AH32, 'sp', 850, 'tc', 2.4);
G.clbhd      = struct('t', 16.0, 'st', [1 300 11 100 15], 'sy', AH32, 'sp', 850, 'tc', 1.9);
G.girder_cl  = struct('t', 20.0, 'sy', AH32, 'sp', 900, 'tc', 2.9);
G.girder     = struct('t', 16.0, 'sy', AH32, 'sp', 900, 'tc', 2.9);
G.stringer   = struct('t', 14.0, 'sy', AH32, 'sp', 900, 'tc', 2.9);
G.bilge      = struct('t', 19.5, 'sy', AH32, 'tc', 2.7);
S.G = G;
el = struct('kind', [], 'stype', [], 'E', [], 'sy', [], 'b', [], 'tp', [], 'hw', [], 'tw', [], 'bf', [], ...
            'tf', [], 'l', [], 'lp', [], 's', [], 'z', [], 'y', [], 'tag', {{}}, 'grp', {{}});
ck = zeros(0,2); cp = {};            % hard-corner keys and pieces (insertion ordered)
GIR = [0 5400 10800 16200]; STR = [7800 13000 18200];
YB = S.B/2; YI = S.B/2 - WDS; D = S.D;
    function addel(kind, stype, sy, b, s, tp, hw, tw, bf, tf, l, lp, z, y, tag, grp)
        el.kind(end+1) = kind; el.stype(end+1) = stype; el.E(end+1) = E; el.sy(end+1) = sy; el.b(end+1) = b;
        el.s(end+1) = s; el.tp(end+1) = tp; el.hw(end+1) = hw; el.tw(end+1) = tw; el.bf(end+1) = bf; el.tf(end+1) = tf;
        el.l(end+1) = l; el.lp(end+1) = lp; el.z(end+1) = z; el.y(end+1) = y; el.tag{end+1} = tag; el.grp{end+1} = grp;
    end
    function w = panel(p0, p1, gname, tag)
        gp = G.(gname); Wp_ = hypot(p1(1)-p0(1), p1(2)-p0(2));
        np_ = max(round(Wp_ / gp.sp) - 1, 0); sp_ = Wp_ / (np_ + 1); st_ = gp.st;
        for jp = 1:np_
            fp = jp / (np_ + 1);
            addel(0, st_(1), gp.sy, sp_, sp_, gp.t, st_(2), st_(3), st_(4), st_(5), FR, FR, p0(2) + fp*(p1(2)-p0(2)), p0(1) + fp*(p1(1)-p0(1)), tag, gname);
        end
        w = sp_ / 2;
    end
    function hc = web(p0, p1, gname, tag, ns)
        gw = G.(gname); Ww = hypot(p1(1)-p0(1), p1(2)-p0(2));
        hc = min(20 * gw.t, 0.25 * Ww); Wpw = Ww - 2*hc;
        for jw = 1:ns
            fw = (hc + (jw - 0.5) * Wpw / ns) / Ww;
            addel(1, 0, gw.sy, Wpw/ns, gw.sp, gw.t, 0, 0, 0, 0, FR, Ww, p0(2) + fw*(p1(2)-p0(2)), p0(1) + fw*(p1(1)-p0(1)), tag, gname);
        end
    end
    function C(y, z, w, gname)
        key = [round(y*10)/10, round(z*10)/10];
        kc = find(ck(:,1) == key(1) & ck(:,2) == key(2), 1);
        if isempty(kc), ck(end+1,:) = key; cp{end+1} = zeros(0,3); kc = size(ck,1); end
        cp{kc}(end+1,:) = [w, G.(gname).t, G.(gname).sy];
    end
for sg = [-1 1]
    w = panel([sg*YB D], [sg*YI D], 'deck_wing', 'deck'); C(sg*YB, D, w, 'deck_wing'); C(sg*YI, D, w, 'deck_wing');
    w = panel([sg*YI D], [0 D], 'deck_cargo', 'deck'); C(sg*YI, D, w, 'deck_cargo'); C(0, D, w, 'deck_cargo');
    ys = [GIR YI];
    for k = 1:numel(ys)-1
        w = panel([sg*ys(k) 0], [sg*ys(k+1) 0], 'bottom', 'bottom'); C(sg*ys(k), 0, w, 'bottom'); C(sg*ys(k+1), 0, w, 'bottom');
        w = panel([sg*ys(k) HDB], [sg*ys(k+1) HDB], 'innerbot', 'innerbottom'); C(sg*ys(k), HDB, w, 'innerbot'); C(sg*ys(k+1), HDB, w, 'innerbot');
    end
    for yg = [GIR(2:end) YI]
        hc = web([sg*yg 0], [sg*yg HDB], 'girder', 'girder', nstrip); C(sg*yg, 0, hc, 'girder'); C(sg*yg, HDB, hc, 'girder');
    end
    th = linspace(-pi/2, 0, nbilge + 1); arc = RB * (pi/2) / nbilge;
    for k = 1:nbilge
        tm = 0.5 * (th(k) + th(k+1));
        addel(2, 0, G.bilge.sy, arc, arc, G.bilge.t, 0, 0, 0, 0, FR, FR, RB + RB*sin(tm), sg*(YI + RB*cos(tm)), 'bilge', 'bilge');
    end
    zs = [RB STR D]; zi = [HDB STR D];
    for k = 1:numel(zs)-1
        w = panel([sg*YB zs(k)], [sg*YB zs(k+1)], 'side', 'side'); C(sg*YB, zs(k), w, 'side'); C(sg*YB, zs(k+1), w, 'side');
    end
    for k = 1:numel(zi)-1
        w = panel([sg*YI zi(k)], [sg*YI zi(k+1)], 'innerside', 'innerside'); C(sg*YI, zi(k), w, 'innerside'); C(sg*YI, zi(k+1), w, 'innerside');
    end
    for zst = STR
        hc = web([sg*YI zst], [sg*YB zst], 'stringer', 'stringer', max(floor(nstrip/2), 1)); C(sg*YI, zst, hc, 'stringer'); C(sg*YB, zst, hc, 'stringer');
    end
end
hc = web([0 0], [0 HDB], 'girder_cl', 'girder', nstrip); C(0, 0, hc, 'girder_cl'); C(0, HDB, hc, 'girder_cl');
w = panel([0 HDB], [0 D], 'clbhd', 'clbhd'); C(0, HDB, w, 'clbhd'); C(0, D, w, 'clbhd');
for k = 1:size(ck,1)
    for q = 1:size(cp{k},1)
        addel(2, 0, cp{k}(q,3), cp{k}(q,1), cp{k}(q,1), cp{k}(q,2), 0, 0, 0, 0, FR, FR, ck(k,2), ck(k,1), 'corner', 'corner');
    end
end
f = fieldnames(el);
for k = 1:numel(f), if isnumeric(el.(f{k})), el.(f{k}) = el.(f{k})(:); end, end
el.tag = el.tag(:); el.grp = el.grp(:);
S.el = el; S.N = numel(el.z);
S.el.tc = tc_of(S);
end

function tc = tc_of(S)
el = S.el; G = S.G; N = numel(el.z); tc = zeros(N,1); B = S.B; D = S.D;
for i = 1:N
    y = el.y(i); z = el.z(i);
    switch el.tag{i}
        case 'deck',        if abs(y) > B/2 - 2400 + 1, tc(i) = G.deck_wing.tc; else, tc(i) = G.deck_cargo.tc; end
        case 'bottom',      tc(i) = G.bottom.tc;
        case 'innerbottom', tc(i) = G.innerbot.tc;
        case 'side',        tc(i) = G.side.tc;
        case 'innerside',   tc(i) = G.innerside.tc;
        case 'clbhd',       tc(i) = G.clbhd.tc;
        case {'girder', 'stringer'}, tc(i) = G.girder.tc;
        case 'bilge',       tc(i) = G.bilge.tc;
        otherwise
            if abs(z - D) < 1, if abs(y) > B/2 - 2400 - 1, tc(i) = G.deck_wing.tc; else, tc(i) = G.deck_cargo.tc; end
            elseif abs(z) < 1, tc(i) = G.bottom.tc;
            elseif abs(z - 2600) < 1, tc(i) = G.innerbot.tc;
            elseif abs(abs(y) - B/2) < 1, tc(i) = G.side.tc;
            elseif abs(y) < 1, tc(i) = G.clbhd.tc;
            else, tc(i) = G.innerside.tc;
            end
    end
end
end
