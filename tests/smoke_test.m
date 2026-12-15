function smoke_test()
%SMOKE_TEST  Installation check (about one minute).
%
%   1. Table 3 is recomputed and compared with results/reference.
%      The table is deterministic, so it must match to rounding error.
%   2. One short Monte Carlo run is executed for every policy used in the
%      system-level results.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'), fullfile(root,'experiments'));
p   = default_params();
LUT = build_beta_lut(p);

% ---- 1. Table 3 -------------------------------------------------------------------
pols = {'dp','pervehicle_cap','pervehicle','mean_exp','sqrt','proportional','uniform'};
[G, A] = gap_instance(p, LUT, pols);
ref = read_table3(fullfile(root, 'results', 'reference', 'table3_optimality_gap.csv'));
dev_gap   = max(abs(G - ref.gap));
dev_alloc = max(abs(A(:) - ref.alloc(:)));
fprintf('Table 3: max deviation %.2e %% (gap), %d (allocation)\n', dev_gap, dev_alloc);
assert(dev_gap < 1e-6 && dev_alloc == 0, 'Table 3 does not match the reference results');
fprintf('  mean-exponent rule: %.2f %% over the DP optimum\n', G(4));

% ---- 2. Monte Carlo ---------------------------------------------------------------
for b = {'pervehicle_cap','sqrt','proportional','uniform'}
  o = run_monte_carlo(b{1}, 20, p, LUT, 3);
  assert(isfinite(o.beam_err_deg) && o.n_events > 0, 'Monte Carlo run failed');
  fprintf('  %-15s %3d handovers, mean beam error %.3f deg\n', b{1}, o.n_events, o.beam_err_deg);
end
fprintf('smoke_test passed\n');
end

function ref = read_table3(file)
fid = fopen(file, 'r');
fgetl(fid);                                   % header row
ref.gap = []; ref.alloc = [];
while true
  ln = fgetl(fid);
  if ~ischar(ln), break; end
  c = strsplit(ln, ',');
  ref.gap(end+1,1)   = str2double(c{2});
  ref.alloc(end+1,:) = str2double(c(3:end));
end
fclose(fid);
end
