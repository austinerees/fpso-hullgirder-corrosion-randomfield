function hg_savefig(f, name)
%HG_SAVEFIG  Export a figure as 300 ppi TIFF, vector PDF and PNG preview into ../figures.
here = fileparts(fileparts(mfilename('fullpath'))); od = fullfile(here, 'figures');
if ~exist(od, 'dir'), mkdir(od); end
set(findall(f, '-property', 'FontName'), 'FontName', 'Times New Roman');
print(f, fullfile(od, [name '.tiff']), '-dtiff', '-r300');
print(f, fullfile(od, [name '.pdf']), '-dpdf', '-painters');
print(f, fullfile(od, [name '.png']), '-dpng', '-r300');
close(f);
end
