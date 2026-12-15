function V = road_network(K, p, mode, V)
%ROAD_NETWORK  Vehicle mobility on a 3GPP TR 37.885 urban grid.
%
%   V = road_network(K, p, 'spawn')       creates K vehicles
%   V = road_network(K, p, 'advance', V)  moves every vehicle by one frame
%
%   Roads form a Manhattan grid of p.grid_x by p.grid_y blocks with
%   p.n_lanes lanes of width p.lane_w per direction. Vehicles drive along
%   the roads and turn left or right with probability p.p_turn at each
%   intersection. A vehicle that leaves the served area is replaced by a new
%   one. Each vehicle carries its own IMM-EKF track (field tr).
switch mode
  case 'spawn'
    for k = K:-1:1
      v = new_vehicle(p);
      v = imm_init(v, p);
      V(k) = v;
    end
  case 'advance'
    for k = 1:numel(V)
      V(k).pos = V(k).pos + V(k).vel*p.dt;
      % turn decision when the vehicle enters an intersection
      gx = mod(V(k).pos(1), p.grid_x);
      gy = mod(V(k).pos(2), p.grid_y);
      near_int = (min(gx, p.grid_x - gx) < 4) && (min(gy, p.grid_y - gy) < 4);
      if near_int && ~V(k).in_int
        if rand < p.p_turn
          s = 1 - 2*(rand < 0.5);
          R = [0 -s; s 0];                  % 90-degree turn
          V(k).vel = R*V(k).vel;
        end
        V(k).in_int = true;
      elseif ~near_int
        V(k).in_int = false;
      end
      if norm(V(k).pos) > p.d_edge + 200     % left the served area
        v = new_vehicle(p);
        v = imm_init(v, p);
        V(k) = v;
      end
    end
end
end

function v = new_vehicle(p)
%NEW_VEHICLE  Place a vehicle on a random lane, heading along the road.
%   The order and number of random draws is fixed so that a given seed
%   always produces the same traffic.
if rand < 0.5                               % horizontal road
  y  = round((rand*2 - 1))*p.grid_y + (rand < 0.5)*0;
  y  = y + (randi(p.n_lanes) - 0.5)*p.lane_w*(1 - 2*(rand < 0.5));
  x  = (rand*2 - 1)*(p.d_edge + 120);
  hd = [1; 0]*(1 - 2*(rand < 0.5));
else                                        % vertical road
  x  = round((rand*2 - 1))*p.grid_x;
  x  = x + (randi(p.n_lanes) - 0.5)*p.lane_w*(1 - 2*(rand < 0.5));
  y  = (rand*2 - 1)*(p.d_edge + 120);
  hd = [0; 1]*(1 - 2*(rand < 0.5));
end
sp = p.v_range(1) + diff(p.v_range)*rand;
v.pos    = [x; y];
v.vel    = hd*sp;
v.in_int = false;
v.los    = rand < los_prob(norm(v.pos));
end

function v = imm_init(v, p)
%IMM_INIT  Start the IMM-EKF track at the vehicle state with P0 = diag(25,25,4,4).
v.tr.gnb = p.gNB(1,:);
for j = 1:p.nModes
  v.tr.x{j} = [v.pos; v.vel];
  v.tr.P{j} = diag([25 25 4 4]);
end
v.tr.mu    = ones(p.nModes,1)/p.nModes;
v.tr.x_hat = [v.pos; v.vel];
v.tr.P_hat = diag([25 25 4 4]);
end

function pl = los_prob(d2D)
%LOS_PROB  TR 38.901 UMi LoS probability.
d2D = max(d2D, 10);
pl  = min(18./d2D, 1).*(1 - exp(-d2D/36)) + exp(-d2D/36);
end
