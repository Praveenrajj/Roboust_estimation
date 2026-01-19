% Code comes originally from a MATLAB Kalman Filter toolbox. It has been modified a little. 
% The original code in the toolbox was used for Russell and Norvig's "Artificial Intelligence: a Modern Approach" Prentice Hall, 2003.

% X(t+1) = F X(t) + noise(Q)
% Y(t) = H X(t) + noise(R)

state_size = 1;
obs_size = 2;
F = [0.2 0.4;1 0];
H = [1;0];
% F = [1 0 1 0; 0 1 0 1; 0 0 1 0; 0 0 0 1]; 
% H = [1 0 0 0; 0 1 0 0];
Q = 0.1*eye(state_size);
R = 1*eye(obs_size);
% initx = [10 10 1 0]';
initx=[0;0];
init_R_x = 10*eye(state_size);

T = 15;
[x,y] = sample_lds(F, H, Q, R, initx, T);

[x_out, R_x, R_xx] = kalman_set(y, F, H, Q, R, initx, init_R_x);

dfilt = x([1 2],:) - x_out([1 2],:);
mse_filt = sqrt(sum(sum(dfilt.^2)));