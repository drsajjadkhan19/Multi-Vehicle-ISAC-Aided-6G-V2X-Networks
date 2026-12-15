function run_parallel(mode)
%RUN_PARALLEL  Run the experiments in seven background MATLAB sessions.
%
%   run_parallel          full run (1000 Monte Carlo runs per point)
%   run_parallel('quick') 20 runs per point
%
%   Every Monte Carlo run sets its own seed, so splitting the work does not
%   change any number. Each session writes a log file to results/<mode>/logs.
%   When all sessions have finished, draw the figures with
%       run_all(mode, {'figures'})
%   Requires a MATLAB installation that can be started from the system
%   shell (macOS or Linux). No toolbox is needed.
if nargin < 1 || isempty(mode), mode = 'full'; end
switch lower(mode)
  case 'full',  n_seeds = 1000;
  case 'quick', n_seeds = 20;
  otherwise, error('run_parallel: mode must be ''full'' or ''quick''');
end
root   = fileparts(mfilename('fullpath'));
resdir = fullfile(root, 'results', mode);
logdir = fullfile(resdir, 'logs');
if ~exist(logdir, 'dir'), mkdir(logdir); end
paths = sprintf('addpath(''%s'',''%s'');', fullfile(root,'src'), fullfile(root,'experiments'));
jobs = {'main',     sprintf('exp_main_results(''%s'',%d)', resdir, n_seeds);
        'regime40', sprintf('exp_sensitivity(''regime40'',''%s'',%d)', resdir, n_seeds);
        'regime20', sprintf('exp_sensitivity(''regime20'',''%s'',%d)', resdir, n_seeds);
        'regime10', sprintf('exp_sensitivity(''regime10'',''%s'',%d)', resdir, n_seeds);
        'si',       sprintf('exp_sensitivity(''si'',''%s'',%d)', resdir, n_seeds);
        'mp',       sprintf('exp_sensitivity(''mp'',''%s'',%d)', resdir, n_seeds);
        'betanoise',sprintf('exp_sensitivity(''betanoise'',''%s'',%d)', resdir, n_seeds)};
exe = fullfile(matlabroot, 'bin', 'matlab');
for i = 1:size(jobs,1)
  code = sprintf('%s %s; exit', paths, jobs{i,2});
  cmd  = sprintf('"%s" -nodisplay -batch "%s" > "%s" 2>&1 &', exe, code, ...
                 fullfile(logdir, ['log_' jobs{i,1} '.txt']));
  system(cmd);
  fprintf('started %s\n', jobs{i,1});
end
fprintf('Logs: %s\n', logdir);
end
