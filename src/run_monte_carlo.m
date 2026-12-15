function out = run_monte_carlo(policy, K, p, LUT, n_seeds)
%RUN_MONTE_CARLO  System-level Monte Carlo evaluation of one allocation policy.
%
%   out = run_monte_carlo(policy, K, p, LUT, n_seeds)
%     policy   allocation rule (allocate_policy)
%     K        number of vehicles in the cell
%     p        parameters (default_params)
%     LUT      beta_k / c_k table (build_beta_lut)
%     n_seeds  number of independent runs (default p.n_seeds)
%
%   Each run simulates p.sim_time seconds in frames of p.dt. Per frame:
%   the LoS state evolves, each vehicle is measured when it is scheduled and
%   in LoS (IMM-EKF update) or coasts otherwise, its handover probability
%   P_HO,k follows from the filter covariance, Eq. (10), and every
%   p.alloc_period frames the sensing budget is re-allocated. When the
%   predicted time to the QoS floor drops below D_exec + D_prewarn, a
%   handover is executed with a beam error drawn from the filter covariance
%   projected to the horizon p.tau, and a new vehicle enters.
%
%   Run s uses seed 1000 + s for both random number streams, so every
%   policy sees the same traffic. With the rand('twister', s) and
%   randn('state', s) calls, MATLAB reproduces the published numbers exactly.
%
%   Output fields (means over all handover events of all runs):
%     beam_err_deg, beam_ci   mean |beam error| [deg] and 95% CI half-width
%     T_int_ms, T_ci          mean interruption time [ms] and 95% CI
%     fail_rate, fail_ci      handover failure rate [%] and 95% CI
%     p_mis                   share of handovers with |e| > Theta/2 [%]
%     err_median              median |beam error| [deg]
%     n_events, n_seeds       number of handovers and runs
if nargin < 5, n_seeds = p.n_seeds; end
frames = round(p.sim_time/p.dt);
T = []; Fl = []; E = [];

for s = 1:n_seeds
  rand('twister', 1000 + s); randn('state', 1000 + s);
  p.K_eff = K;
  V   = road_network(K, p, 'spawn');
  n_s = repmat(floor(p.Ns_total/K), K, 1);
  Pmax = 1e6;                               % track considered lost beyond this

  for t = 1:frames
    d = zeros(K,1); pho = zeros(K,1); bet = zeros(K,1);
    cc = zeros(K,1); tq = zeros(K,1);
    for k = 1:K
      d(k) = norm(V(k).pos);
      V(k).los = los_state(V(k).los, d(k), p);

      % sensing: measure when scheduled and in LoS, otherwise coast
      m_k = max(1, round(p.n_ref/max(n_s(k), 1)));
      if V(k).los && mod(t, m_k) == 0
        th = atan2(V(k).pos(2), V(k).pos(1));
        R  = sensing_crlb(n_s(k), sensing_snr(d(k), p), p, th);
        z  = [d(k); th] + chol(R, 'lower')*randn(2,1);
        V(k).tr = immekf_step(V(k).tr, z, R, p, road_headings(V(k)));
      else
        V(k).tr = imm_coast(V(k).tr, p);
        if trace(V(k).tr.P_hat) > Pmax
          V(k) = respawn_one(p); continue
        end
      end

      trP    = trace(V(k).tr.P_hat(1:2,1:2));
      pho(k) = normcdf_local((d(k) - p.d_edge)/sqrt(max(trP, eps)));
      [bet(k), cc(k)] = lookup_beta_c(LUT, d(k));
      tq(k)  = time_to_qos(V(k), d(k), p);
    end

    if mod(t-1, p.alloc_period) == 0
      if p.weight_by_pho, w = pho.*cc; else, w = cc; end
      n_s = allocate_policy(policy, w, bet, p, [], []);
    end

    for k = 1:K
      % beyond the QoS radius the vehicle is served by a neighbouring gNB
      if norm(V(k).pos) > p.d_qos_eff(V(k).los)
        V(k) = respawn_one(p); continue
      end
      if tq(k) <= p.D_exec + p.D_prewarn
        e = sqrt(beam_var_filter(V(k), p))*randn;
        [Ti, fl] = handover_execute(e, p.use_prepositioning, tq(k), p);
        T(end+1) = Ti*1e3; Fl(end+1) = fl; E(end+1) = rad2deg(abs(e)); %#ok<AGROW>
        V(k) = respawn_one(p);
      end
    end
    V = road_network(K, p, 'advance', V);
  end
end

out.beam_err_deg = mean(E);  out.beam_ci = 1.96*std(E)/sqrt(max(numel(E),1));
out.T_int_ms     = mean(T);  out.T_ci    = 1.96*std(T)/sqrt(max(numel(T),1));
out.fail_rate    = 100*mean(Fl); out.fail_ci = 196*std(Fl)/sqrt(max(numel(Fl),1));
out.n_events     = numel(T); out.n_seeds = n_seeds;
out.p_mis        = 100*mean(E > rad2deg(p.HPBW/2));
if isempty(E), out.err_median = NaN; else, out.err_median = median(E); end
end

% =========================================================================
function tr = imm_coast(tr, p)
%IMM_COAST  Prediction-only step when no measurement is available.
if ~isfield(p, 'P_cap'), p.P_cap = 1e5; end
dt = p.dt; F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
G  = [0.5*dt^2 0; 0 0.5*dt^2; dt 0; 0 dt]; Q = G*(p.sigma_a^2*eye(2))*G';
for j = 1:p.nModes
  tr.x{j} = F*tr.x{j}; tr.P{j} = F*tr.P{j}*F' + Q;
end
tr.x_hat = F*tr.x_hat; tr.P_hat = F*tr.P_hat*F' + Q;
for j = 1:p.nModes
  d = diag(tr.P{j});
  if any(d > p.P_cap), tr.P{j} = tr.P{j}*min(1, p.P_cap/max(d)); end
end
d = diag(tr.P_hat);
if any(d > p.P_cap), tr.P_hat = tr.P_hat*min(1, p.P_cap/max(d)); end
end

function v = beam_var_filter(V, p)
%BEAM_VAR_FILTER  Filter covariance predicted over p.tau and projected onto
%   the bearing seen from the target gNB.
dt = p.dt; F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
G  = [0.5*dt^2 0; 0 0.5*dt^2; dt 0; 0 dt]; Q = G*(p.sigma_a^2*eye(2))*G';
x = V.tr.x_hat; P = V.tr.P_hat;
for s = 1:round(p.tau/dt), x = F*x; P = F*P*F' + Q; end
tg = p.gNB(2,:)'; dx = x(1) - tg(1); dy = x(2) - tg(2);
r2 = max(dx^2 + dy^2, eps);
J  = [-dy/r2, dx/r2, 0, 0];
v  = J*P*J';
end

function tau = time_to_qos(V, d, p)
%TIME_TO_QOS  Time until the vehicle reaches the QoS radius of its LoS state.
if V.los, dq = p.d_qos_los; else, dq = p.d_qos_nlos; end
vr = (V.pos'*V.vel)/max(d, eps);           % radial speed
if d >= dq,   tau = 0;   return; end
if vr <= 0.1, tau = 1.0; return; end
tau = min((dq - d)/vr, 1.0);
end

function h = road_headings(V)
%ROAD_HEADINGS  Candidate headings: straight on, left turn, right turn.
psi = atan2(V.vel(2), V.vel(1));
h   = [psi; psi + pi/2; psi - pi/2];
end

function v = respawn_one(p)
%RESPAWN_ONE  New vehicle replacing one that has left or handed over.
Vt = road_network(1, p, 'spawn'); v = Vt(1);
end
