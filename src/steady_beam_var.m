function v = steady_beam_var(d, n_s, p)
%STEADY_BEAM_VAR  Predicted beam-pointing variance at the handover instant.
%
%   v = steady_beam_var(d, n_s, p)
%     d    distance of the vehicle from the serving gNB [m]
%     n_s  allocated sensing subcarriers
%   Runs the Riccati recursion of a constant-velocity EKF at a reference
%   geometry (azimuth 0.5 rad) to steady state. The update interval is
%   round(n_ref/n_s) frames, stretched by the LoS duty cycle, Eq. (9). The
%   steady-state covariance is predicted over the horizon p.tau and projected
%   onto the bearing seen from the target gNB.
dt = p.dt; F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
G  = [0.5*dt^2 0; 0 0.5*dt^2; dt 0; 0 dt];
Q  = G*(p.sigma_a^2*eye(2))*G';
th  = 0.5; pos = [d*cos(th); d*sin(th)];
pL  = min(18/max(d,10), 1)*(1 - exp(-max(d,10)/36)) + exp(-max(d,10)/36);
m_sched = max(1, round(p.n_ref/max(n_s,1)));    % frames between measurements
m_eff   = m_sched/max(pL, 0.02);                % stretched by the LoS duty cycle
R  = sensing_crlb(n_s, sensing_snr(d, p), p, th);
px = pos(1); py = pos(2); r2 = px^2 + py^2; r = sqrt(r2);
H  = [px/r py/r 0 0; -py/r2 px/r2 0 0];
P  = diag([25 25 4 4]);
for it = 1:300
  Pp = P;
  for s = 1:round(m_eff), Pp = F*Pp*F' + Q; end
  S  = H*Pp*H' + R; Kg = Pp*H'/S;
  Pn = (eye(4) - Kg*H)*Pp; Pn = 0.5*(Pn + Pn');
  if norm(Pn - P, 'fro') < 1e-13*max(1, norm(P, 'fro')), P = Pn; break; end
  P = Pn;
end
tg = p.gNB(2,:)'; x = [pos; 30; 0];
for s = 1:round(p.tau/dt), x = F*x; P = F*P*F' + Q; end
dx = x(1) - tg(1); dy = x(2) - tg(2); rr2 = max(dx^2 + dy^2, eps);
J  = [-dy/rr2, dx/rr2, 0, 0];
v  = J*P*J';
end
