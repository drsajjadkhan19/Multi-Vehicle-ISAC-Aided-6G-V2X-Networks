function los = los_state(los_prev, d2D, p)
%LOS_STATE  One step of the two-state Markov line-of-sight process.
%
%   los = los_state(los_prev, d2D, p)
%   The stationary LoS probability equals the TR 38.901 UMi LoS probability
%   at the current range, and the mean NLoS sojourn time is p.T_block.
d2D = max(d2D, 10);
pL  = min(18/d2D, 1)*(1 - exp(-d2D/36)) + exp(-d2D/36);
pL  = min(max(pL, 0.02), 0.98);
mu_nlos = p.dt/p.T_block;                   % NLoS -> LoS transition probability
mu_los  = mu_nlos*(1 - pL)/pL;              % LoS -> NLoS, from detailed balance
if los_prev
  los = ~(rand < mu_los);
else
  los = (rand < mu_nlos);
end
end
