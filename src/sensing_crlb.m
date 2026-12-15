function R = sensing_crlb(n_s, snr_lin, p, theta)
%SENSING_CRLB  Range and angle measurement covariance, Eqs. (7)-(8).
%
%   R = sensing_crlb(n_s, snr_lin, p, theta)
%     n_s      allocated sensing subcarriers
%     snr_lin  sensing SNR (linear)
%     theta    azimuth of the vehicle seen from the gNB [rad]
%   Returns R = diag([var_range, var_angle]) with
%     var_angle = 6 / (SNR n_s pi^2 cos^2(theta) (Nt^2 - 1))
%     var_range = c^2 / ((2 pi)^2 SNR n_s Df_span^2),
%     Df_span^2 = (Nsc df)^2 / 12  (second moment of the fixed tone span).
%
%   Optional field p.sigma_mp_deg: multipath angular error floor [deg] that
%   does not decrease with n_s. Absent or zero means no floor.
if nargin < 4, theta = 0; end
n_s   = max(round(n_s), 1);
cos2  = max(cos(theta)^2, 0.05);            % avoids the end-fire singularity
span2 = (p.Nsc_total*p.df)^2/12;
var_r  = p.c^2 / ((2*pi)^2 * snr_lin * n_s * span2);
var_th = 6 / (snr_lin * n_s * pi^2 * cos2 * (p.Nt^2 - 1));
if isfield(p, 'sigma_mp_deg') && p.sigma_mp_deg > 0
  var_th = var_th + deg2rad(p.sigma_mp_deg)^2;
end
R = diag([var_r, var_th]);
end
