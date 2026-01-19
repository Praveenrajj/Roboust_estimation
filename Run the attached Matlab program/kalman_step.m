function [xnew, R_x_new, R_xx_new] = kalman_step(F, H, Q, R, y, x, R_x, startup)

% Processing setup
if startup
  xpred = x;
  R_x_pred = R_x;
else
  xpred = F*x;
  R_x_pred = F*R_x*F' + Q;
end

%Intermediate Processing
e = y - H*xpred; 
n = length(e);
state_size = length(F);
S = H*R_x_pred*H' + R;
state_size = length(R_x);
K = R_x_pred*H'*inv(S);

%Final solutions
xnew = xpred + K*e;
R_x_new = (eye(state_size) - K*H)*R_x_pred;
R_xx_new = (eye(state_size) - K*H)*F*R_x;

