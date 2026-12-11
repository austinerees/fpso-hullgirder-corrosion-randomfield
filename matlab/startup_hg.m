function startup_hg()
%STARTUP_HG  Add the ETH_HullGirder MATLAB toolbox folders to the path.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'core'), fullfile(here, 'fe'), fullfile(here, 'analysis'), fullfile(here, 'viz'));
if ~exist(fullfile(here, 'results'), 'dir'), mkdir(fullfile(here, 'results')); end
if ~exist(fullfile(here, 'figures'), 'dir'), mkdir(fullfile(here, 'figures')); end
end
