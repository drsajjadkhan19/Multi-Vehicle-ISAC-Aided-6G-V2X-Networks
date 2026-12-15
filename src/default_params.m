function p = default_params()
%DEFAULT_PARAMS  Simulation parameters used for all results in the paper.
%
%   p = default_params() returns a struct with the system, channel,
%   mobility, tracking, sensing and handover parameters (Table 2 of the
%   paper). Every experiment starts from this struct and changes only the
%   parameter it sweeps.

% ---- Carrier and waveform ------------------------------------------------
p.fc        = 28e9;               % carrier frequency [Hz]
p.c         = 299792458;          % speed of light [m/s]
p.lambda    = p.c/p.fc;           % wavelength [m]
p.B         = 400e6;              % system bandwidth [Hz]
p.df        = 120e3;              % subcarrier spacing [Hz]
p.Nsc_total = 100;                % tones spanning the sensing band
p.NF_dB     = 8;                  % receiver noise figure [dB]
p.Ptx_dBm   = 33;                 % gNB transmit power [dBm]

% ---- Antenna arrays ------------------------------------------------------
p.Nt         = 64;                % UPA elements per axis
p.HPBW       = deg2rad(102/p.Nt); % half-power beamwidth [rad] (about 1.59 deg)
p.Gt_dBi     = 27;                % gNB array gain, communication link [dBi]
p.Gr_dBi     = 5;                 % vehicle antenna gain [dBi]
p.G_sens_dBi = 27;                % gNB array gain on each radar leg [dBi]
p.rcs        = 10;                % vehicle radar cross section [m^2]

% ---- Network layout: serving gNB and six neighbours ----------------------
p.d_ISD  = 500;                   % inter-site distance [m]
ang      = (0:5)'*pi/3;
p.gNB    = [0 0; p.d_ISD*cos(ang) p.d_ISD*sin(ang)];
p.d_edge = p.d_ISD/2;             % cell-edge distance [m]

% ---- 3GPP TR 38.901 UMi-Street Canyon shadow fading ------------------------
p.sf_los_dB  = 4.0;               % LoS shadow fading std [dB]
p.sf_nlos_dB = 7.82;              % NLoS shadow fading std [dB]

% ---- 3GPP TR 37.885 urban grid mobility ------------------------------------
p.grid_x  = 433;                  % block length [m]
p.grid_y  = 250;                  % block width [m]
p.lane_w  = 3.5;                  % lane width [m]
p.n_lanes = 3;                    % lanes per direction
p.v_range = [60 120]/3.6;         % speed range [m/s]
p.p_turn  = 0.25;                 % turn probability at an intersection

% ---- Blockage (two-state Markov LoS process) -------------------------------
p.T_block = 0.40;                 % mean blockage (NLoS) duration [s]

% ---- Timing --------------------------------------------------------------
p.dt           = 0.010;           % frame duration [s]
p.tau          = 0.080;           % beam prediction horizon [s]
p.alloc_period = 5;               % re-allocation period [frames]
p.D_exec       = 0.050;           % handover execution delay [s]
p.D_prewarn    = 0.030;           % pre-warning margin [s]

% ---- Handover interruption model, Eqs. (17)-(18) ---------------------------
p.T_prep      = 0.0042;           % preparation time [s]
p.T_rach      = 0.0080;           % random access time [s]
p.load_factor = 0.035;            % RACH contention growth per extra vehicle
p.T_sweep     = 0.00021;          % time per codebook beam [s]
p.Nb          = 64;               % codebook size
p.T_fine      = 0.0010;           % local beam refinement time [s]
p.Rmin        = 250e6;            % QoS rate floor [bit/s]

% ---- Motion model and IMM-EKF ------------------------------------------------
p.sigma_a   = 4.0;                % process acceleration std [m/s^2]
p.turn_rate = 0.25;               % coordinated-turn rate [rad/s]
p.nModes    = 3;                  % CV, left turn, right turn
p.sigma_psi = deg2rad(5);         % road-heading prior std [rad]
p.Pi        = [0.94 0.03 0.03;    % mode transition probability matrix
               0.10 0.90 0.00;
               0.10 0.00 0.90];
p.P_cap     = 1e5;                % covariance ceiling during long coasts

% ---- Sensing resource allocation -----------------------------------------
p.Ns_total = 100;                 % sensing budget N_s [subcarriers]
p.n_min    = 4;                   % per-vehicle floor n_min
p.n_ref    = 36;                  % allocation for one measurement per frame

% ---- Policy options (defaults reproduce the paper) ----------------------
p.use_prepositioning = true;      % pre-position the target beam
p.weight_by_pho      = true;      % weights w_k = P_HO,k * c_k

% ---- Monte Carlo -----------------------------------------------------------
p.sim_time = 1.0;                 % duration of one run [s]
p.n_seeds  = 1000;                % independent runs per operating point

% ---- QoS radius, solved separately for LoS and NLoS ------------------------
p.d_qos_los  = solve_dqos(p, true);
p.d_qos_nlos = solve_dqos(p, false);
p.d_qos_eff  = @(los) (los)*p.d_qos_los + (~los)*p.d_qos_nlos;
end

function dq = solve_dqos(p, los)
%SOLVE_DQOS  Distance at which the link rate falls to p.Rmin (bisection).
lo = 10; hi = 2000;
for it = 1:80
  mid = 0.5*(lo + hi);
  [~, r] = link_budget(mid, p, los);
  if r > p.Rmin, lo = mid; else, hi = mid; end
end
dq = 0.5*(lo + hi);
end
