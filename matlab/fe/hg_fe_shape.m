function F = hg_fe_shape(name)
%HG_FE_SHAPE  Final deformed state of an FE run for the 3-D figures: nodes, shells, displacements and
%  equivalent plastic strain.  Read from fe/runs/<name>.frd once and cached as results/fe_shape_<name>.mat,
%  so the (large) .frd files are not needed to redraw the figures.
here = fileparts(fileparts(mfilename('fullpath')));
cf = fullfile(here, 'results', ['fe_shape_' name '.mat']); fr = fullfile(here, 'fe', 'runs', [name '.frd']);
usecache = exist(cf, 'file') == 2;
if usecache && exist(fr, 'file') == 2, dc = dir(cf); df = dir(fr); usecache = dc.datenum >= df.datenum; end
if usecache
    S = load(cf); F = S.F; return
end
if ~exist(fr, 'file'), error('neither %s nor %s found', cf, fr); end
F = hg_fe_read_frd(fr); F = rmfield(F, 'S');
save('-mat', cf, 'F');
end
