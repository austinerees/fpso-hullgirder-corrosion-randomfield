function [L, P] = hg_section_mst3(e, nw)
%HG_SECTION_MST3  Cross-section line model of Nishihara's MST-3 box girder.
%  Data (Shi et al. 2023, doi:10.3390/jmse11020373): square 720 x 720 mm, plates 3.05 mm,
%  flat bars 50 x 3.05 mm at 180 mm on all four sides (inward), frame span 540 mm,
%  sigma_Y = 278 MPa, E = 206 GPa, nu = 0.3.   e = target element size (mm), nw = web divisions.
if nargin < 1, e = 20; end
if nargin < 2, nw = 4; end
P.B = 720; P.D = 720; P.s = 180; P.t = 3.05; P.hw = 50; P.tw = 3.05; P.a = 540;
P.sy = 278; P.E = 206000; P.nu = 0.3; P.Mu_test = 5.88e8; P.Mu_FE_lit = 5.74e8;
L = hg_line_model();
B = P.B; D = P.D; s = P.s;
% four panels: [start point, end point, outward normal]
pans = { [0 D], [B D], [0 1];     % deck (y from 0 to B)
         [0 0], [B 0], [0 -1];    % bottom
         [0 0], [0 D], [-1 0];    % port side
         [B 0], [B D], [1 0] };   % starboard side
names = {'DECK','BOTTOM','SIDEP','SIDES'};
for ip = 1:4
    A = pans{ip,1}; Bp = pans{ip,2}; n = pans{ip,3};
    W = norm(Bp - A); u = (Bp - A) / W; nf = round(W / s);
    for f = 1:nf                                         % plate fields between stiffeners / corners
        q1 = A + (f-1)*s*u; q2 = A + f*s*u;
        L = hg_line_add(L, q1, q2, max(2, round(s/e)), P.t, ['PL_' names{ip}], 1, n, ip, n, [(f-1)*s f*s W], [0 0]);
    end
    for j = 1:nf-1                                       % stiffeners pointing inward
        r = A + j*s*u;
        L = hg_line_add(L, r, r - P.hw*n, nw, P.tw, ['ST_' names{ip}], 2, [0 0], ip, n, [j*s j*s W], u);
    end
end
end
