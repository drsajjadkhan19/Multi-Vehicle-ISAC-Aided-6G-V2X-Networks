function [T_int, failed] = handover_execute(beam_err, prepositioned, tau_qos, p)
%HANDOVER_EXECUTE  Interruption time and failure of one handover, Eqs. (17)-(18).
%
%   [T_int, failed] = handover_execute(beam_err, prepositioned, tau_qos, p)
%     beam_err       beam-pointing error at the handover instant [rad]
%     prepositioned  true if the target beam was pre-positioned
%     tau_qos        time left before the link falls below the QoS floor [s]
%   A pre-positioned beam within Theta/2 needs only the local refinement
%   T_fine. A larger error adds a partial codebook sweep in proportion to the
%   error. Without pre-positioning the full codebook is swept. The handover
%   fails if T_int exceeds tau_qos.
if prepositioned && abs(beam_err) <= p.HPBW/2
  T_align = p.T_fine;
elseif prepositioned
  frac    = min(1, abs(beam_err)/(p.HPBW*p.Nb/2));
  T_align = p.T_fine + frac*p.Nb*p.T_sweep;
else
  T_align = p.Nb*p.T_sweep;
end
T_int  = p.T_prep + p.T_rach*(1 + p.load_factor*(p.K_eff - 1)) + T_align;
failed = tau_qos < T_int;
end
