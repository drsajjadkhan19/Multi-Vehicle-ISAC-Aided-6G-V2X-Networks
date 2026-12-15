function n_s = allocate_policy(policy, w, beta, p, vtab, n_grid)
%ALLOCATE_POLICY  Divide the sensing budget N_s among K vehicles.
%
%   n_s = allocate_policy(policy, w, beta, p, vtab, n_grid)
%     policy  allocation rule (see below)
%     w       [K x 1] weights w_k = P_HO,k * c_k
%     beta    [K x 1] scaling exponents beta_k
%     p       parameters (uses p.Ns_total, p.n_min, p.n_ref)
%     vtab    [numel(n_grid) x K] cost table, only for 'dp'
%     n_grid  allocation grid of vtab, only for 'dp'
%   Returns integer allocations n_s that sum to p.Ns_total.
%
%   Rules, for the problem  min sum_k w_k n_k^(-beta_k)  s.t.  sum_k n_k = N_s,
%   n_k >= n_min (Problem (14)):
%     'pervehicle_cap'  water-filling with the per-vehicle exponents beta_k,
%                       n_k = (beta_k w_k / lambda)^(1/(1+beta_k)), lambda by
%                       bisection, n_min <= n_k <= n_ref. "Proposed" in the
%                       system-level results (Figs. 2-6, Table 4).
%     'pervehicle'      the same without the upper limit n_ref.
%     'mean_exp'        mean-exponent rule: every vehicle receives n_min and
%                       the remaining budget is split in proportion to
%                       w_k^(1/(1+beta)), beta = mean(beta_k). "Proposed" in
%                       Table 3.
%     'sqrt'            n_k proportional to w_k^(1/2) (assumes beta = 1)
%     'proportional'    n_k proportional to w_k
%     'uniform'         equal split
%     'dp'              exact integer optimum by dynamic programming
K = numel(w); w = max(w(:), realmin); beta = beta(:);
switch lower(policy)
  case 'dp',             n_s = dp_optimal(vtab, n_grid, p, K); return
  case 'pervehicle',     n_s = waterfill(w, beta, p, K, false); return
  case 'pervehicle_cap', n_s = waterfill(w, beta, p, K, true);  return
  case 'mean_exp',       raw = w.^(1/(1 + mean(beta)));
  case 'sqrt',           raw = w.^(0.5);
  case 'proportional',   raw = w;
  case 'uniform',        raw = ones(K,1);
  otherwise, error('allocate_policy: unknown policy "%s"', policy);
end
n_s = largest_remainder(raw, p.Ns_total, p.n_min, K);
end

function n = waterfill(w, beta, p, K, use_cap)
%WATERFILL  Box-constrained water-filling with per-vehicle exponents.
%   Stationarity gives n_k = (beta_k w_k / lambda)^(1/(1+beta_k)). The box
%   n_min <= n_k <= n_cap is applied by clipping inside the bisection on
%   lambda, which is exact for a separable convex objective. The continuous
%   solution is rounded and repaired to meet the budget exactly.
if nargin < 5, use_cap = false; end
nmin_eff = min(p.n_min, max(1, floor(p.Ns_total/K)));
if use_cap && isfield(p, 'n_ref'), ncap = p.n_ref; else, ncap = p.Ns_total; end
clip = @(x) min(ncap, max(nmin_eff, x));
f = @(lam) sum(clip((beta.*w/lam).^(1./(1 + beta))));
lo = 1e-30; hi = 1e30;
for it = 1:60
  mid = sqrt(lo*hi);
  if f(mid) > p.Ns_total, lo = mid; else, hi = mid; end
  if hi/lo < 1 + 1e-9, break; end
end
raw = clip((beta.*w/sqrt(lo*hi)).^(1./(1 + beta)));
n = round(raw);
% integer repair: add or remove one subcarrier at a time where the marginal
% gain beta_k w_k / n_k^(1+beta_k) is largest (or smallest)
while sum(n) ~= p.Ns_total
  if sum(n) < p.Ns_total
    cand = find(n < ncap); if isempty(cand), break; end
    [~, i] = max(beta(cand).*w(cand)./(n(cand).^(1 + beta(cand))));
    n(cand(i)) = n(cand(i)) + 1;
  else
    cand = find(n > nmin_eff); if isempty(cand), break; end
    [~, i] = min(beta(cand).*w(cand)./(n(cand).^(1 + beta(cand))));
    n(cand(i)) = n(cand(i)) - 1;
  end
end
end

function n = largest_remainder(raw, N, nmin, K)
%LARGEST_REMAINDER  n_min per vehicle plus a proportional split of the rest.
%   If the budget cannot cover K*n_min, the floor is lowered to floor(N/K).
if N < K*nmin, nmin = max(1, floor(N/K)); end
if N < K*nmin, error('budget %d cannot cover K = %d vehicles', N, K); end
raw   = max(raw(:), realmin); raw = raw/sum(raw);
free  = N - K*nmin;
ideal = raw*free; n = floor(ideal);
left  = free - sum(n);
[~, ord] = sort(ideal - n, 'descend');
if left > 0, n(ord(1:left)) = n(ord(1:left)) + 1; end
n = n + nmin;
end

function n = dp_optimal(vtab, n_grid, p, K)
%DP_OPTIMAL  Exact integer optimum of Problem (14) by dynamic programming.
N = p.Ns_total; nmin = p.n_min;
J = inf(K, N+1); A = zeros(K, N+1);
for b = nmin:N
  i = find(n_grid == b, 1);
  if ~isempty(i), J(1,b+1) = vtab(i,1); A(1,b+1) = b; end
end
for k = 2:K
  for b = k*nmin:N
    best = inf; barg = 0;
    for v = nmin:(b - (k-1)*nmin)
      i = find(n_grid == v, 1);
      if isempty(i) || ~isfinite(J(k-1, b-v+1)), continue; end
      val = J(k-1, b-v+1) + vtab(i,k);
      if val < best, best = val; barg = v; end
    end
    J(k,b+1) = best; A(k,b+1) = barg;
  end
end
n = zeros(K,1); b = N;
for k = K:-1:1, n(k) = A(k,b+1); b = b - n(k); end
end
