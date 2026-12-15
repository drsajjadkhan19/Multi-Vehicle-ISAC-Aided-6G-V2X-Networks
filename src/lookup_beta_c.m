function [beta, c] = lookup_beta_c(LUT, d)
%LOOKUP_BETA_C  Linear interpolation of beta_k and c_k at distance d.
%   Distances outside the table are clamped to its end points.
d = min(max(d, LUT.d(1)), LUT.d(end));
a = find(LUT.d <= d, 1, 'last');
if a >= numel(LUT.d), a = numel(LUT.d) - 1; end
f    = (d - LUT.d(a))/(LUT.d(a+1) - LUT.d(a));
beta = (1 - f)*LUT.beta(a) + f*LUT.beta(a+1);
c    = (1 - f)*LUT.c(a)    + f*LUT.c(a+1);
end
