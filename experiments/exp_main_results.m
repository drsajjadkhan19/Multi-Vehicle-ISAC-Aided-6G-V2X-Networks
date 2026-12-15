function exp_main_results(outdir, n_seeds)
%EXP_MAIN_RESULTS  Table 3, Figs. 2-5 and the beta_k-versus-range table.
%
%   exp_main_results(outdir, n_seeds)
%     outdir   output folder for the CSV files (created if needed)
%     n_seeds  Monte Carlo runs per operating point (1000 in the paper)
%
%   Files written to outdir:
%     table3_optimality_gap.csv    cost over the DP optimum and allocations
%     fig2_allocation_profile.csv  allocation versus P_HO for K = 8
%     fig3_beam_error_vs_K.csv     beam error, 95% CI and events versus K
%     fig4_sensing_budget.csv      beam error versus N_s at K = 20
%     fig5_blockage_duration.csv   beam error, T_int, failures versus T_block
%     beta_vs_range.csv            fitted scaling exponent beta_k versus range
p = default_params();
if nargin >= 2 && ~isempty(n_seeds), p.n_seeds = n_seeds; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
ns  = p.n_seeds;
LUT = build_beta_lut(p);

% ---- Table 3: optimality gap on the 5-vehicle instance -------------------------
[G, A, pols] = gap_instance(p, LUT, ...
  {'dp','pervehicle_cap','pervehicle','mean_exp','sqrt','proportional','uniform'});
fid = fopen(fullfile(outdir, 'table3_optimality_gap.csv'), 'w');
fprintf(fid, 'policy,gap_percent,n_1,n_2,n_3,n_4,n_5\n');
for b = 1:numel(pols)
  fprintf(fid, '%s,%.15g', pols{b}, G(b)); fprintf(fid, ',%d', A(b,:)); fprintf(fid, '\n');
end
fclose(fid);
fprintf('Table 3 done\n');

% ---- Fig. 3: beam-pointing error versus number of vehicles --------------------
Ks  = [5 10 20 30 40]';
pol = {'pervehicle_cap','sqrt','proportional','uniform'};
M = zeros(numel(Ks),4); Mci = M; Nev = M;
for a = 1:numel(Ks)
  for b = 1:4
    o = run_monte_carlo(pol{b}, Ks(a), p, LUT, ns);
    M(a,b) = o.beam_err_deg; Mci(a,b) = o.beam_ci; Nev(a,b) = o.n_events;
  end
  fprintf('Fig. 3: K = %d done\n', Ks(a));
end
write_csv(fullfile(outdir, 'fig3_beam_error_vs_K.csv'), ...
  {'K','err_proposed_deg','err_sqrt_deg','err_proportional_deg','err_uniform_deg', ...
   'ci_proposed','ci_sqrt','ci_proportional','ci_uniform', ...
   'events_proposed','events_sqrt','events_proportional','events_uniform'}, ...
  [Ks M Mci Nev]);

% ---- Fig. 4: sensing budget sweep at K = 20 ------------------------------------
Nv   = [40 60 80 100 140 200]';
pol4 = {'pervehicle_cap','sqrt','uniform'};
M4   = zeros(numel(Nv),3);
for a = 1:numel(Nv)
  q = p; q.Ns_total = Nv(a);
  for b = 1:3
    o = run_monte_carlo(pol4{b}, 20, q, LUT, ns);
    M4(a,b) = o.beam_err_deg;
  end
  fprintf('Fig. 4: N_s = %d done\n', Nv(a));
end
write_csv(fullfile(outdir, 'fig4_sensing_budget.csv'), ...
  {'Ns','err_proposed_deg','err_sqrt_deg','err_uniform_deg'}, [Nv M4]);

% ---- Fig. 5: mean blockage duration sweep at K = 20 -----------------------------
Tb = [0.1 0.2 0.4 0.8 1.6]';
M5 = zeros(numel(Tb),6);
for a = 1:numel(Tb)
  q  = p; q.T_block = Tb(a);
  Lq = build_beta_lut(q);
  o1 = run_monte_carlo('pervehicle_cap', 20, q, Lq, ns);
  o2 = run_monte_carlo('uniform',        20, q, Lq, ns);
  M5(a,:) = [o1.beam_err_deg o2.beam_err_deg o1.T_int_ms o2.T_int_ms ...
             o1.fail_rate o2.fail_rate];
  fprintf('Fig. 5: T_block = %.1f s done\n', Tb(a));
end
write_csv(fullfile(outdir, 'fig5_blockage_duration.csv'), ...
  {'T_block_s','err_proposed_deg','err_uniform_deg','Tint_proposed_ms', ...
   'Tint_uniform_ms','fail_proposed_pct','fail_uniform_pct'}, [Tb M5]);

% ---- beta_k versus range -----------------------------------------------------------
write_csv(fullfile(outdir, 'beta_vs_range.csv'), {'d_m','beta'}, [LUT.d LUT.beta]);

% ---- Fig. 2: allocation profile across 8 vehicles -------------------------------
K2  = 8;
pho = linspace(0.02, 0.95, K2)';
be  = zeros(K2,1); w = zeros(K2,1);
for k = 1:K2
  d = 120 + 40*k;                           % 160 m to 440 m in 40 m steps
  [be(k), ck] = lookup_beta_c(LUT, d);
  w(k) = pho(k)*ck;
end
pol2 = {'pervehicle_cap','sqrt','proportional','uniform'};
A2 = zeros(4, K2);
for b = 1:4, A2(b,:) = allocate_policy(pol2{b}, w, be, p, [], [])'; end
write_csv(fullfile(outdir, 'fig2_allocation_profile.csv'), ...
  {'P_HO','n_proposed','n_sqrt','n_proportional','n_uniform'}, [pho A2']);
fprintf('Main results written to %s\n', outdir);
end
