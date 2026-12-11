function hg_panel_label(ax, txt)
%HG_PANEL_LABEL  Bold panel title, left aligned: e.g. '(A) Sagging'.
title(ax, txt, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
end
