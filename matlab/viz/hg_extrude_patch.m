function h = hg_extrude_patch(ax, S, val, len, clim_)
%HG_EXTRUDE_PATCH  3-D rendering of the midship section extruded over one frame space: each
%  Smith element is drawn as a strip (its plate width) plus, for stiffener elements, the web,
%  coloured by val (N x 1).  Coordinates in m.
el = S.el; N = numel(el.z); hold(ax, 'on');
if nargin < 4, len = 4.8; end
for i = 1:N
    y = el.y(i) / 1e3; z = el.z(i) / 1e3; b = el.b(i) / 1e3;
    % plate strip orientation from the member tag
    switch el.tag{i}
        case {'deck', 'bottom', 'innerbottom'}, dy = b/2; dz = 0; n = [0 -1]*sign(z - 11.6) ;
        case {'side', 'innerside', 'clbhd', 'girder'}, dy = 0; dz = b/2; n = [-sign(y) 0];
        case 'stringer', dy = b/2; dz = 0; n = [0 -1];
        otherwise, dy = b/2.8; dz = b/2.8; n = [0 0];
    end
    Y = [y-dy y+dy y+dy y-dy]; Z = [z-dz z+dz z+dz z-dz]; Xc = [0 0 len len];
    h = patch(ax, Xc, Y, Z, val(i), 'EdgeColor', 'none');
    if el.kind(i) == 0 && el.hw(i) > 0
        hw = el.hw(i) / 1e3; if strcmp(el.tag{i}, 'deck'), n = [0 -1]; elseif strcmp(el.tag{i}, 'bottom') || strcmp(el.tag{i}, 'innerbottom'), n = [0 1]; end
        if strcmp(el.tag{i}, 'side'), n = [-sign(y) 0]; elseif strcmp(el.tag{i}, 'innerside'), n = [sign(y) 0]; elseif strcmp(el.tag{i}, 'clbhd'), n = [1 0]; end
        patch(ax, [0 0 len len], [y y+n(1)*hw y+n(1)*hw y], [z z+n(2)*hw z+n(2)*hw z], val(i), 'EdgeColor', 'none');
    end
end
if nargin >= 5 && ~isempty(clim_), caxis(ax, clim_); end
axis(ax, 'equal'); view(ax, [-38 22]); xlabel(ax, 'x (m)'); ylabel(ax, 'y (m)'); zlabel(ax, 'z (m)');
end
