function [x_out, R_x, R_xx] = kalman(y, F, H, Q, R, init_x, init_R_x)

[os T] = size(y);
state_size = size(F,1);

x_out = zeros(state_size, T);
R_x = zeros(state_size, state_size, T);
R_xx = zeros(state_size, state_size, T);

for t=1:T
  if t==1
    prevx = init_x;
    prevV = init_R_x;
    startupornot = 1;
  else
    prevx = x_out(:,t-1);
    prevV = R_x(:,:,t-1);
    startupornot = 0;
  end
  [x_out(:,t), R_x(:,:,t), R_xx(:,:,t)] = kalman_step(F, H, Q, R, y(:,t), prevx, prevV, startupornot);
end