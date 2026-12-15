function exp_sensitivity(part, outdir, n_seeds)
%EXP_SENSITIVITY  Sensitivity and operating-regime analyses (Section 6.1).
%
%   exp_sensitivity(part, outdir, n_seeds)
%     part     'si'         residual self-interference sweep    (Table 4)
%              'mp'         multipath angular error floor
%              'betanoise'  estimation noise on beta_k (Table 3 instance)
%              'regime10', 'regime20', 'regime40'
%                           array size sweep at K = 10, 20, 40  (Fig. 6)
%              'all'        all of the above in sequence
%     outdir   output folder for the CSV files
%     n_seeds  Monte Carlo runs per operating point (1000 in the paper)
%
%   Every analysis starts from default_params and changes only the
%   parameter it sweeps. The Monte Carlo columns compare the proposed policy
%   ('pervehicle_cap') with uniform allocation:
%     err_*   mean beam-pointing error [deg]     ci_*    95% CI half-width
%     pmis_*  share of handovers with |e| > Theta/2 [%]
%     Tint_*  mean interruption time [ms]        fail_*  failure rate [%]
%     events  number of handover events
if nargin < 1 || isempty(part), part = 'all'; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
p = default_params();
if nargin >= 3 && ~isempty(n_seeds), p.n_seeds = n_seeds; end
ns = p.n_seeds;
switch lower(part)
  case 'all'
    for q = {'betanoise','si','mp','regime10','regime20','regime40'}
      exp_sensitivity(q{1}, outdir, ns);
    end
  case 'si',        run_si(p, ns, outdir);
  case 'mp',        run_mp(p, ns, outdir);
  case 'betanoise', run_betanoise(p, outdir);
  case {'regime10','regime20','regime40'}
    run_regime(p, ns, outdir, str2double(part(7:end)));
  otherwise
    error('exp_sensitivity: unknown part "%s"', part);
end
end

% =========================================================================
function h = mc_header()
h = {'err_proposed_deg','err_uniform_deg','ci_proposed','ci_uniform', ...
     'pmis_proposed_pct','pmis_uniform_pct','Tint_proposed_ms','Tint_uniform_ms', ...
     'fail_proposed_pct','fail_uniform_pct','events'};
end

function row = mc_pair(q, LUT, K, ns)
%MC_PAIR  Proposed versus uniform allocation at one operating point.
o1 = run_monte_carlo('pervehicle_cap', K, q, LUT, ns);
o2 = run_monte_carlo('uniform',        K, q, LUT, ns);
row = [o1.beam_err_deg o2.beam_err_deg o1.beam_ci o2.beam_ci ...
       o1.p_mis o2.p_mis o1.T_int_ms o2.T_int_ms o1.fail_rate o2.fail_rate ...
       o1.n_events];
end

function G = gaps(q, LUT)
%GAPS  Excess cost over DP of four rules on the Table 3 instance [%].
G = gap_instance(q, LUT, {'dp','mean_exp','pervehicle','sqrt','uniform'});
G = G(2:end)';
end

% ---- Table 4: residual self-interference ---------------------------------------
function run_si(p, ns, outdir)
% sic_dB = -1 denotes ideal cancellation. The SINR loss is evaluated at the
% cell edge (250 m) relative to ideal cancellation.
sic = [Inf 120 110 100 90 80]; M = [];
for a = 1:numel(sic)
  q = p; q.sic_dB = sic(a);
  L = build_beta_lut(q);
  loss = 10*log10(sensing_snr(250, p)/sensing_snr(250, q));
  M(a,:) = [sic(a) loss min(L.beta) max(L.beta) gaps(q, L) mc_pair(q, L, 20, ns)]; %#ok<AGROW>
  fprintf('Self-interference: SIC = %g dB done\n', sic(a));
end
M(~isfinite(M)) = -1;
write_csv(fullfile(outdir, 'table4_self_interference.csv'), ...
  [{'sic_dB','sinr_loss_dB','beta_min','beta_max','gap_mean_exp','gap_pervehicle', ...
    'gap_sqrt','gap_uniform'}, mc_header()], M);
end

% ---- Multipath angular error floor ----------------------------------------------
function run_mp(p, ns, outdir)
sig = [0 0.05 0.1 0.2]; M = [];
for a = 1:numel(sig)
  q = p; q.sigma_mp_deg = sig(a);
  L = build_beta_lut(q);
  M(a,:) = [sig(a) min(L.beta) max(L.beta) gaps(q, L) mc_pair(q, L, 20, ns)]; %#ok<AGROW>
  fprintf('Multipath floor: %.2f deg done\n', sig(a));
end
write_csv(fullfile(outdir, 'multipath_floor.csv'), ...
  [{'sigma_mp_deg','beta_min','beta_max','gap_mean_exp','gap_pervehicle', ...
    'gap_sqrt','gap_uniform'}, mc_header()], M);
end

% ---- Estimation noise on beta_k ---------------------------------------------------
function run_betanoise(p, outdir)
% Zero-mean Gaussian errors of standard deviation sd are added to each
% beta_k before allocation (2000 draws per level); the cost is always
% evaluated with the true model.
LUT = build_beta_lut(p);
K = 5; dists = [150 240 310 380 430]; pho = [0.05 0.14 0.31 0.63 0.92]';
n_grid = (p.n_min:p.Ns_total - (K-1)*p.n_min)';
vtab = zeros(numel(n_grid), K); be = zeros(K,1); w = zeros(K,1);
for k = 1:K
  [be(k), ck] = lookup_beta_c(LUT, dists(k));
  w(k) = pho(k)*ck;
  for i = 1:numel(n_grid)
    vtab(i,k) = pho(k)*steady_beam_var(dists(k), n_grid(i), p);
  end
end
J    = @(n) sum(arrayfun(@(k) vtab(find(n_grid == n(k), 1), k), 1:K));
base = J(allocate_policy('dp', w, be, p, vtab, n_grid));
sd = [0 0.05 0.1 0.2 0.3]; nd = 2000; M = [];
randn('state', 2027);
for a = 1:numel(sd)
  ge = zeros(nd,1); gl = ge;
  for r = 1:nd
    bn = max(be + sd(a)*randn(K,1), 0.05);
    ge(r) = 100*(J(allocate_policy('mean_exp',   w, bn, p, [], [])) - base)/base;
    gl(r) = 100*(J(allocate_policy('pervehicle', w, bn, p, [], [])) - base)/base;
    if sd(a) == 0, ge(:) = ge(1); gl(:) = gl(1); break; end
  end
  M(a,:) = [sd(a) mean(ge) prctile_local(ge, 95) mean(gl) prctile_local(gl, 95)]; %#ok<AGROW>
end
write_csv(fullfile(outdir, 'beta_estimation_noise.csv'), ...
  {'noise_std','mean_exp_gap_mean','mean_exp_gap_p95','pervehicle_gap_mean', ...
   'pervehicle_gap_p95'}, M);
fprintf('Beta estimation noise done\n');
end

% ---- Fig. 6: array size and beamwidth ------------------------------------------------
function run_regime(p, ns, outdir, K)
% N_t elements per axis, HPBW = 102/N_t deg, codebook size N_b = N_t, and
% sensing array gain scaled with the aperture, G = 27 dBi + 20 log10(N_t/64).
Nt = [16 32 64 128 256]; M = [];
for a = 1:numel(Nt)
  q = p; q.Nt = Nt(a); q.HPBW = deg2rad(102/Nt(a)); q.Nb = Nt(a);
  q.G_sens_dBi = p.G_sens_dBi + 20*log10(Nt(a)/64);
  L = build_beta_lut(q);
  M(a,:) = [Nt(a) rad2deg(q.HPBW) mc_pair(q, L, K, ns)]; %#ok<AGROW>
  fprintf('Operating regime: K = %d, N_t = %d done\n', K, Nt(a));
end
write_csv(fullfile(outdir, sprintf('fig6_regime_K%d.csv', K)), ...
  [{'Nt','hpbw_deg'}, mc_header()], M);
end

function v = prctile_local(x, pc)
%PRCTILE_LOCAL  Percentile without the Statistics Toolbox (nearest rank).
x = sort(x(:));
i = max(1, min(numel(x), ceil(pc/100*numel(x))));
v = x(i);
end
