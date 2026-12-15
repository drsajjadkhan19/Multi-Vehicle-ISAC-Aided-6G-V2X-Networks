function [G, A, pols, be] = gap_instance(p, LUT, pols)
%GAP_INSTANCE  Allocation cost on the 5-vehicle instance of Table 3.
%
%   [G, A, pols, be] = gap_instance(p, LUT, pols)
%   Vehicles at 150, 240, 310, 380 and 430 m with handover probabilities
%   0.05, 0.14, 0.31, 0.63 and 0.92. The cost of an allocation is
%   sum_k P_HO,k sigma_k^2(n_k), with sigma_k^2 from steady_beam_var. The
%   first entry of pols must be 'dp'; G(b) is the excess cost of policy b
%   over the DP optimum in percent, A(b,:) its allocation, be the exponents.
K = 5; dists = [150 240 310 380 430]; pho = [0.05 0.14 0.31 0.63 0.92]';
n_grid = (p.n_min:p.Ns_total - (K-1)*p.n_min)';
vtab = zeros(numel(n_grid), K); be = zeros(K,1); w = zeros(K,1);
for k = 1:K
  [be(k), ck] = lookup_beta_c(LUT, dists(k));
  w(k) = pho(k)*ck;
  for i = 1:numel(n_grid)
    vtab(i,k) = pho(k)*steady_beam_var(dists(k), n_grid(i), p);
  end
end
G = zeros(numel(pols),1); A = zeros(numel(pols), K); base = NaN;
for b = 1:numel(pols)
  n = allocate_policy(pols{b}, w, be, p, vtab, n_grid);
  A(b,:) = n';
  J = 0;
  for k = 1:K, J = J + vtab(find(n_grid == n(k), 1), k); end
  if b == 1, base = J; end
  G(b) = 100*(J - base)/base;
end
end
