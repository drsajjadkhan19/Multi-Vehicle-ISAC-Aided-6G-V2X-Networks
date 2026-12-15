function [snr_lin, rate, is_los] = link_budget(d, p, force_los)
%LINK_BUDGET  Downlink SNR and achievable rate, Eqs. (1)-(2).
%
%   [snr_lin, rate, is_los] = link_budget(d, p, force_los)
%   Uses the TR 38.901 UMi-Street Canyon path loss plus a shadow-fading
%   margin of one standard deviation. force_los is passed to pathloss_umi.
if nargin < 3, force_los = []; end
[PL_dB, is_los] = pathloss_umi(d, p, force_los);
if is_los, sf = p.sf_los_dB; else, sf = p.sf_nlos_dB; end
PL_dB   = PL_dB + sf;
G_dB    = p.Gt_dBi + p.Gr_dBi;
N0_dBm  = -174 + p.NF_dB + 10*log10(p.B);
snr_dB  = p.Ptx_dBm + G_dB - PL_dB - N0_dBm;
snr_lin = 10.^(snr_dB/10);
rate    = p.B*log2(1 + snr_lin);
end
