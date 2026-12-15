function run_all(mode, parts)
%RUN_ALL  Reproduce the numerical results and figures of the paper.
%
%   run_all                 full run (1000 Monte Carlo runs per point)
%   run_all('quick')        same experiments with 20 runs per point (minutes)
%   run_all(mode, parts)    run selected parts only:
%                           'main'         Table 3, Figs. 2-5, beta_k vs range
%                           'sensitivity'  Table 4, multipath floor, beta noise, Fig. 6
%                           'figures'      draw Figs. 2-6 from the CSV files
%
%   Results:  results/<mode>/*.csv
%   Figures:  figures/<mode>/*.eps and *.png
%
%   The reference results of the paper (1000 runs) are in results/reference.
%   Their figures can be drawn without any simulation:
%       make_figures('results/reference', 'figures/reference')
if nargin < 1 || isempty(mode), mode = 'full'; end
if nargin < 2 || isempty(parts), parts = {'main','sensitivity','figures'}; end
if ischar(parts), parts = {parts}; end
switch lower(mode)
  case 'full',  n_seeds = 1000;
  case 'quick', n_seeds = 20;
  otherwise, error('run_all: mode must be ''full'' or ''quick''');
end

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'), fullfile(root,'experiments'), ...
        fullfile(root,'plotting'), fullfile(root,'tests'));
resdir = fullfile(root, 'results', mode);
figdir = fullfile(root, 'figures', mode);

t0 = tic;
for i = 1:numel(parts)
  switch lower(parts{i})
    case 'main',        exp_main_results(resdir, n_seeds);
    case 'sensitivity', exp_sensitivity('all', resdir, n_seeds);
    case 'figures',     make_figures(resdir, figdir);
    otherwise, error('run_all: unknown part "%s"', parts{i});
  end
end
fprintf('run_all(''%s'') finished in %.1f min\n', mode, toc(t0)/60);
end
