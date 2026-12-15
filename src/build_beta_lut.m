function LUT = build_beta_lut(p)
%BUILD_BETA_LUT  Scaling exponent beta_k and coefficient c_k versus range.
%
%   LUT = build_beta_lut(p) fits the power law sigma^2(n) = c n^(-beta),
%   Eq. (13), to the steady-state beam variance (steady_beam_var) by
%   least squares in the log-log domain over n = {4, 8, 14, 22, 30, 36},
%   at ranges d = 60:20:460 m. Fields: LUT.d, LUT.beta, LUT.c.
LUT.d    = (60:20:460)';
LUT.beta = zeros(numel(LUT.d),1);
LUT.c    = LUT.beta;
ng = [4 8 14 22 30 36];
for a = 1:numel(LUT.d)
  d = LUT.d(a); v = zeros(numel(ng),1);
  for i = 1:numel(ng)
    v(i) = steady_beam_var(d, ng(i), p);
  end
  pf = polyfit(log(ng(:)), log(v), 1);
  LUT.beta(a) = -pf(1);
  LUT.c(a)    = exp(pf(2));
end
end
