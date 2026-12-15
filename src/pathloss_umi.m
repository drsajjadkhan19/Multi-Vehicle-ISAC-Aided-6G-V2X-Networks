function [PL_dB, is_los] = pathloss_umi(d2D, p, force_los)
%PATHLOSS_UMI  3GPP TR 38.901 UMi-Street Canyon path loss.
%
%   [PL_dB, is_los] = pathloss_umi(d2D, p, force_los)
%     d2D        ground distance to the gNB [m]
%     p          parameter struct (uses p.fc, p.c)
%     force_los  true/false to fix the LoS state; empty to draw it from the
%                LoS probability of TR 38.901 Table 7.4.2-1
%   Returns the LoS or NLoS path loss of TR 38.901 Table 7.4.1-1 in dB,
%   without shadow fading. Antenna heights: hBS = 10 m, hUT = 1.5 m.
hBS = 10; hUT = 1.5;
d2D = max(d2D, 10);                         % validity floor of the model
d3D = sqrt(d2D.^2 + (hBS - hUT)^2);
fcG = p.fc/1e9;

% LoS probability (TR 38.901 Table 7.4.2-1, UMi)
pLoS = min(18./d2D, 1).*(1 - exp(-d2D/36)) + exp(-d2D/36);
if nargin >= 3 && ~isempty(force_los)
  is_los = force_los;
else
  is_los = rand < pLoS;
end

% Breakpoint distance with effective environment height hE = 1 m
hE  = 1.0;
dBP = 4*(hBS - hE)*(hUT - hE)*p.fc/p.c;

if d2D <= dBP
  PL_los = 32.4 + 21*log10(d3D) + 20*log10(fcG);
else
  PL_los = 32.4 + 40*log10(d3D) + 20*log10(fcG) ...
           - 9.5*log10(dBP^2 + (hBS - hUT)^2);
end

if is_los
  PL_dB = PL_los;
else
  PL_nlos = 35.3*log10(d3D) + 22.4 + 21.3*log10(fcG) - 0.3*(hUT - 1.5);
  PL_dB   = max(PL_los, PL_nlos);
end
end
