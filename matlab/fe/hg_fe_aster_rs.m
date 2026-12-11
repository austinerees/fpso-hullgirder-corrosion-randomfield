function hg_fe_aster_rs(base, M, rs)
%HG_FE_ASTER_RS  Add the Faulkner welding residual stress (same field as the CalculiX twin, see
%  hg_fe_residual) to a code_aster deck written by hg_fe_write_aster_bending / _panel:
%   .mail : element groups RS1..RSn (elements sharing one longitudinal stress value)
%   .comm : SIG0 = CREA_CHAMP(ELGA_SIEF_R, AFFE SIXX on each group, PROL_ZERO) and
%           ETAT_INIT=_F(SIGM=SIG0) in STAT_NON_LINE.  SIXX is the longitudinal stress because the
%           COQUE_3D local x axis is the projection of global X (girder axis) on the shell.
%  Element c of the extruded mesh belongs to cross-section segment mod(c-1, ns)+1.
if isempty(rs), return; end
ns = size(M.seg, 1); me = size(M.Q, 1); sv = rs(mod((1:me)' - 1, ns) + 1);
sv = round(sv * 1e3) / 1e3; [u, ~, j] = unique(sv); keep = find(u ~= 0);
% ---- mesh groups (inserted before the final FIN)
txt = fileread([base '.mail']); g = '';
for k = keep(:)'
    g = [g sprintf('GROUP_MA\n RS%d\n%sFINSF\n%%\n', k, sprintf(' M%d\n', find(j == k)))]; %#ok<AGROW>
end
p = regexp(txt, 'FIN\s*$', 'once'); txt = [txt(1:p-1) g 'FIN' newline];
fid = fopen([base '.mail'], 'w'); fwrite(fid, txt); fclose(fid);
% ---- command file
c = fileread([base '.comm']);
a = sprintf('SIG0 = CREA_CHAMP(TYPE_CHAM=''ELGA_SIEF_R'', OPERATION=''AFFE'', MODELE=MODE, PROL_ZERO=''OUI'',\n    AFFE=(\n');
for k = keep(:)', a = [a sprintf('        _F(GROUP_MA=''RS%d'', NOM_CMP=''SIXX'', VALE=%.4f),\n', k, u(k))]; end %#ok<AGROW>
a = [a sprintf('    ))\n')];
i0 = strfind(c, 'RESU = STAT_NON_LINE('); if isempty(i0), error('STAT_NON_LINE not found in %s.comm', base); end
c = [c(1:i0-1) a strrep(c(i0:end), 'RESU = STAT_NON_LINE(', 'RESU = STAT_NON_LINE(ETAT_INIT=_F(SIGM=SIG0), ')];
fid = fopen([base '.comm'], 'w'); fwrite(fid, c); fclose(fid);
end
