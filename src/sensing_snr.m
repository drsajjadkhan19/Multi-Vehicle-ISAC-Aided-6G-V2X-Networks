function snr = sensing_snr(d, p)
%SENSING_SNR  Monostatic radar SNR of a vehicle at distance d, Eq. (3).
%
%   snr = sensing_snr(d, p) returns the linear sensing SNR (or SINR when
%   residual self-interference is enabled).
%
%   The radar equation contains the two-way free-space spreading through the
%   (4*pi)^3 d^4 term. The UMi channel enters only through its excess loss
%   over free space, applied once on each leg:
%
%     SNR = Ptx G^2 lambda^2 sigma_RCS / ((4*pi)^3 d^4 N0) / L_excess^2
%
%   G is the gNB array gain on both legs (p.G_sens_dBi).
%
%   Optional field p.sic_dB: self-interference cancellation depth of the
%   full-duplex front end [dB]. The residual leakage I_SI = Ptx/10^(sic/10)
%   adds to the receiver noise. If the field is absent or Inf, the
%   cancellation is ideal.
d = max(d, 10);
PL_umi_dB = pathloss_umi(d, p, true);       % LoS path for the radar return
PL_fs_dB  = 20*log10(4*pi*d/p.lambda);
L_ex_dB   = max(PL_umi_dB - PL_fs_dB, 0);   % excess loss over free space

num_dB = p.Ptx_dBm + 2*p.G_sens_dBi + 20*log10(p.lambda) + 10*log10(p.rcs);
den_dB = 30*log10(4*pi) + 40*log10(d);
N0_dBm = -174 + p.NF_dB + 10*log10(p.B);

snr_dB = num_dB - den_dB - 2*L_ex_dB - N0_dBm;
snr = 10.^(snr_dB/10);

if isfield(p, 'sic_dB') && isfinite(p.sic_dB)
  I_over_N = 10.^((p.Ptx_dBm - p.sic_dB - N0_dBm)/10);
  snr = snr ./ (1 + I_over_N);
end
end
