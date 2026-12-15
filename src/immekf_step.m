function tr = immekf_step(tr, z, R, p, road_headings)
%IMMEKF_STEP  One IMM-EKF cycle: mixing, mode-matched EKF update, combination.
%
%   tr = immekf_step(tr, z, R, p, road_headings)
%     tr             track struct (x, P, mu per mode; x_hat, P_hat combined)
%     z              measurement [range; azimuth] from the serving gNB
%     R              measurement covariance (sensing_crlb)
%     road_headings  candidate headings [rad] of the road the vehicle is on
%   Modes: 1 constant velocity, 2 and 3 coordinated turns at +/- p.turn_rate.
%   The road-heading prior reweights the columns of the transition matrix
%   with a Gaussian of standard deviation p.sigma_psi.
M  = p.nModes;
Pi = p.Pi;
if nargin >= 5 && ~isempty(road_headings)
  psi = atan2(tr.x{1}(4), tr.x{1}(3));
  res = wrap_to_pi(psi - road_headings(:));
  w   = exp(-(res.^2)/(2*p.sigma_psi^2));
  w   = w/max(sum(w), eps);
  Pi  = Pi .* repmat(w', M, 1);
  Pi  = Pi ./ repmat(max(sum(Pi,2), eps), 1, M);
end

% ---- Mixing ------------------------------------------------------------------
cbar = Pi' * tr.mu;
cbar = max(cbar, 1e-12); cbar = cbar/sum(cbar);
x0 = cell(M,1); P0 = cell(M,1);
for j = 1:M
  x0{j} = zeros(4,1);
  for i = 1:M
    x0{j} = x0{j} + (Pi(i,j)*tr.mu(i)/max(cbar(j), eps)) * tr.x{i};
  end
  P0{j} = zeros(4);
  for i = 1:M
    wij = Pi(i,j)*tr.mu(i)/max(cbar(j), eps);
    dd  = tr.x{i} - x0{j};
    P0{j} = P0{j} + wij*(tr.P{i} + dd*dd');
  end
  P0{j} = cap_cov(P0{j}, p);
end

% ---- Mode-matched EKF updates ------------------------------------------------
ll = zeros(M,1);
for j = 1:M
  [F, Q] = mode_matrices(j, p);
  xp = F*x0{j}; Pp = F*P0{j}*F' + Q;
  [zh, H] = meas_model(xp, tr.gnb);
  y = z - zh; y(2) = wrap_to_pi(y(2));
  S = H*Pp*H' + R;
  S = 0.5*(S + S') + 1e-9*max(1, norm(S))*eye(2);   % symmetric, well conditioned
  Kg = Pp*H'/S;
  tr.x{j} = xp + Kg*y;
  tr.P{j} = (eye(4) - Kg*H)*Pp; tr.P{j} = 0.5*(tr.P{j} + tr.P{j}');
  tr.P{j} = cap_cov(tr.P{j}, p);
  % mode likelihood in the log domain to avoid underflow after long coasts
  ll(j) = -0.5*(y'/S*y) - 0.5*log(max(det(2*pi*S), realmin));
end

% ---- Mode probabilities and combination ----------------------------------------
ll  = ll - max(ll);
lam = exp(ll);
tr.mu = lam .* cbar;
if sum(tr.mu) < realmin, tr.mu = cbar; end
tr.mu = tr.mu/sum(tr.mu);
tr.x_hat = zeros(4,1);
for j = 1:M, tr.x_hat = tr.x_hat + tr.mu(j)*tr.x{j}; end
tr.P_hat = zeros(4);
for j = 1:M
  dd = tr.x{j} - tr.x_hat;
  tr.P_hat = tr.P_hat + tr.mu(j)*(tr.P{j} + dd*dd');
end

% Reinitialise from the measurement if the estimate is not finite
if ~all(isfinite(tr.x_hat)) || ~all(isfinite(tr.P_hat(:)))
  x0v = [z(1)*cos(z(2)); z(1)*sin(z(2)); 0; 0];
  for j = 1:M, tr.x{j} = x0v; tr.P{j} = diag([100 100 50 50]); end
  tr.mu = ones(M,1)/M; tr.x_hat = x0v; tr.P_hat = diag([100 100 50 50]);
end
end

function [F, Q] = mode_matrices(j, p)
%MODE_MATRICES  Transition matrix and process noise of mode j.
dt = p.dt;
if j == 1
  F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
else
  w  = p.turn_rate*(2*(j == 2) - 1);
  sw = sin(w*dt); cw = cos(w*dt);
  F  = [1 0 sw/w -(1-cw)/w; 0 1 (1-cw)/w sw/w; 0 0 cw -sw; 0 0 sw cw];
end
G = [0.5*dt^2 0; 0 0.5*dt^2; dt 0; 0 dt];
Q = G*(p.sigma_a^2*eye(2))*G';
end

function [zh, H] = meas_model(x, gnb)
%MEAS_MODEL  Range-azimuth measurement and its Jacobian.
dx = x(1) - gnb(1); dy = x(2) - gnb(2);
r2 = dx^2 + dy^2; r = sqrt(max(r2, eps));
zh = [r; atan2(dy, dx)];
H  = [dx/r dy/r 0 0; -dy/r2 dx/r2 0 0];
end

function P = cap_cov(P, p)
%CAP_COV  Scale the covariance down to the ceiling p.P_cap if it grows
%   beyond it, which keeps the innovation covariance invertible after a
%   long blockage.
if ~isfield(p, 'P_cap'), cap = 1e5; else, cap = p.P_cap; end
d = diag(P);
if any(d > cap) || any(~isfinite(d))
  sc = min(1, cap/max(max(d), realmin));
  P  = P*sc;
  P  = 0.5*(P + P') + 1e-9*eye(4);
end
end

function a = wrap_to_pi(a)
a = mod(a + pi, 2*pi) - pi;
end
