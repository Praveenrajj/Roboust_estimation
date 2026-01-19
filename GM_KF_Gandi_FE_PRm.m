%Problem: tracking using GPS data for an aircraft in a circular  
%         maneuvering exercise.
%Source:  Gandhi, Mital A.; Robust Kalman Filters Using Generalized 
%         Maximum Likelihood-Type Estimators, PhD Dissertation, 2009
%         (pages 112-113).
%Methods being used: standard-Kalman Filter and robust-Kalman Filter.
%
%Model:
%x(t+1) = F x(t) + noise(W)
%y(t)   = H x(t) + noise(R)
%x:= state vector= | x  | <-- coordinate x
%                  | y  | <-- coordinate y
%                  |xdot| <-- velocity along the coordinate x
%                  |ydot| <-- velocity along the coordinate y: 
%F:= the state transition matrix.
%H:= the observation matrix.
%W:= the state transition covariance matrix.
%R:= the observation covariance matrix.
%
%References:
%[1] Gandhi, M.A.; Mili, L., "Robust Kalman Filter Based on a Generalized 
%    Maximum-Likelihood-Type Estimator," Signal Processing, IEEE 
%    Transactions on , vol.58, no.5, pp.2509,2520, May 2010.
%[2] Mili, L.; Cheniae, M.G.; Vichare, N.S.; Rousseeuw, P.J., "Robust 
%    state estimation based on projection statistics [of power systems]," 
%    Power Systems, IEEE Transactions on , vol.11, no.2, pp.1118,1127, 
%    May 1996.
%
%% Problem 11

clc
clear all
close all
rng('default') %for reproducibility
tic 

T = 1000; %number of time steps to run for

F = [0.2 0.4;1 0];
H = [1 0
    0 1
    1 0
    0 1];
[nm,ns]=size(H); %nm:= number of measurements/ ns:= number of states
W=eye(ns);
R=0.75*eye(nm);
initx=[0;0];
initV=eye(ns);

%%
%Generate true values and measurements 
%state noise
mu=zeros(ns,1);
[U,D,~] = svd(W);
M = randn(ns,T);
M = (U*sqrt(D))*M + mu*ones(1,T);
state_noise = M;
%measurements noise
mu=zeros(nm,1);
[U,D,~] = svd(R);
M = randn(nm,T);
M = (U*sqrt(D))*M + mu*ones(1,T);
meas_noise = M;
%x:= true values
%z:= measurements
x(:,1) = initx;
z(:,1) = H*x(:,1) + meas_noise(:,1);
for t=2:T
    x(:,t) = F*x(:,t-1) + state_noise(:,t);
    z(:,t) = H*x(:,t)   + meas_noise(:,t);
end

%outliers
outliers=10;
i = 1;              % Initialize counter
   
    rnd = zeros(outliers, 1);  % Initialize array to store random indices
    
    % Loop to generate random indices for outliers
    while i <= outliers
        y_rand = round(1 + 999 * rand);  % Generate a random index
        loop = y_rand == rnd;            % Check if the index is already selected
        
        if loop == 1                 % If index is already selected, continue
            continue
        end
        
        rnd(i, 1) = y_rand;  % Store the random index
        i = i + 1;      % Increment the counter
    end
    
    % Loop to modify the time series by adding outliers
    for i = 1:size(rnd, 1)
        z(1,rnd(i, 1)) = -round(1 + 100 * rand);  % Add outliers between 1 and 100  at selected indices
    end
% for i=1:outliers
% z(1,20)=-50;
% z(1,21)=-65;
% z(1,22)=-45;
% z(1,100)=-50;
% z(1,121)=-65;
% z(1,122)=-45;
% z(1,200)=-50;
% z(1,221)=-65;
% z(1,222)=-45;
% z(1,300)=-50;
% z(1,321)=-65;
% z(1,322)=-45;
% end
%%
%Kalman Filter'
tic
x_kf = zeros(ns, T);
V_kf = zeros(ns, ns, T);

for t=1:T
    %Prediction step
    if t==1
        xpred = initx;
        Vpred = initV;
    else
        xpred = F*x_kf(:,t-1);
        Vpred = F*V_kf(:,:,t-1)*F' + W;
    end
    %Correction step
    e = z(:,t) - H*xpred; %error(innovation)
    S = H*Vpred*H' + R;
    K = Vpred*H'*inv(S); %Kalman gain matrix
    x_kf(:,t) = xpred + K*e;
    V_kf(:,:,t) = (eye(ns) - K*H)*Vpred;
end
d_kf = x([1 2],:) - x_kf([1 2],:);
mse_kf = sqrt(sum(sum(d_kf.^2)));

tra_kf=toc;
fprintf("time elapsed for traditional kalman filter %f seconds",tra_kf)
% table(x(1,:)',x_kf(1,:)')
figure(1);
plot(1:T,x(1,:),"-r")
hold on;
plot(1:T,x_kf(1,:),"-b")
plot(1:T,z(1,:),"-g")
xlabel("t")
ylabel("x predicted & z(K) observed &   x actual ")
title("x predicted & z(K) observed &   x actual vs t")
legend("x_actual","x_Predicted","Z_observed")
hold off;
%%
tic
%Robust Kalman Filter
nextent = ns+nm;
x_rkf= zeros(ns, T);
V_rkf= zeros(ns, ns, T);

count=1;
for t=1:T
    %Prediction step
    if t==1
        xpredr= initx;
        Vpredr= initV;
    else
        xpredr= F*x_rkf(:,t-1);
        Vpredr= F*V_rkf(:,:,t-1)*F' + W;
    end
    %Correction step
    %Batch mode linear regression form
    ztild(:,t)=[z(:,t);xpredr];
    Htild=[H;eye(ns)];
    %Projection Statistics [2]
    if t==1
        Z=ztild(:,t);
    else
        Z=[ztild(:,t) ztild(:,t-1)];
    end
    
    % PSi=projectionstatistics(Z);
    PSi=projection(Z);
    d=1.5;
    %d=1.5 yields good statistical efficiency at the Gaussian distribution 
    %without increasing the bias too much under contamination [1].
    for kk=1:nextent
        w(kk)=min(1,(d^2)/(PSi(kk)^2));
        Qw(kk,kk)=w(kk)^2;
    end
    %perform prewhitening
    Rtild=[R zeros(nm,ns); zeros(ns,nm) Vpredr];
    L=chol(Rtild);
    ypw=inv(L)*ztild(:,t);
    A=inv(L)*Htild;
    %IRLS algorithm
    %initialization
    xhat=ones(ns,1);
    rs=ones(ns+nm,1);
    %parameters
    max_iter=20;
    tol=1e-2;
    c=1.5;
    for kk=1:max_iter
        for ii=1:(ns+nm) 
            %QQ = diag(q)
            %q (rs) = Psi(rs)/rs
            %Psi-function Huber Estimator:
            %Psi(rs)= | rs        , for |rs|<=c
            %         | c*sign(rs), for |rs|>c
            if abs(rs(ii,kk))<=c                             
                Q(ii,ii)=1;                                  
            else                                             
                Q(ii,ii)=c*sign(rs(ii,kk))/abs(rs(ii,kk));	 
            end
        end
  %       if count<10
  %           count
  %           % mat_inv=A'*Q*A
  %           W
  % PSi
  % Q
  %       end
        count=count+1;
        xhat(:,kk+1)=(A'*Q*A)\A'*Q*ypw;
        %residuals
        r=ypw-A*xhat(:,kk+1);
        %standardized residuals
        s=1.4826*(1+15/(nm))*median(abs(r));
        for ii=1:nextent
            rs(ii,kk+1)=r(ii)/(w(ii)*s);
        end
        %stopping criterion
        if max(abs(xhat(:,kk+1)-xhat(:,kk)))<tol || kk==max_iter
            x_rkf(:,t)=xhat(:,kk+1);
            break; 
        end
    end
    V_rkf(:,:,t)=1.0369*inv(A'*A)*(A'*Qw*A)*inv(A'*A); %Eq.(38) on [1]
    %It can be proved that for the Huber estimator with c=1.5:
    %E[Psi(rsi)^2]/E[Psi(rsi)']=1.0369
end
d_rkf = x([1 2],:) - x_rkf([1 2],:);
mse_rkf = sqrt(sum(sum(d_rkf.^2)));
r_kf=toc;
fprintf("\ntime elapsed for traditional kalman filter %f seconds\n",r_kf)

%%
%Plot results
figure(2)

plot(x(1,:), x(2,:), 'k-');
hold on
plot(z(1,:), x(2,:), 'g*');
plot(x_kf(1,:), x_kf(2,:), 'rx:');
plot(x_rkf(1,:),x_rkf(2,:),'-g');
hold off; xlabel('x'); ylabel('y');
legend('true value', 'measurement', 'standard KF', 'robust KF', 'Location','southwest')
legend('boxoff');ylim([-200 150]); xlim([-70 70]);
%print('graph1','-dmeta','-r300');
figure(3)
plot(1:T,x(1,:),"-")
hold on;
plot(1:T,x_kf(1,:),"-b")
plot(1:T,z(1,:),"o-")
plot(1:T,x_rkf(1,:),"-r")
xlabel("t")
ylabel(" x actual & x predicted & z(K) observed & x_predicted by robust KF  ")
title("x actual & x predicted & z(K) observed & x_predicted by robust KF vs t")
legend("x_actual","x_Predicted","Z_observed","x_predicted by robust KF")
toc

function [PS]=projection(H)
m=size(H,1);
n=size(H,2);
M = median(H);            % Median of H
% Centering the matrix H
u = H - M;

% Initializing variables
PS_matrix = zeros(size(H, 1), size(H, 1));  % Projection statistics matrix

% Looping through each row of H
for i = 1:size(H, 1)
    v(i, :) = u(i, :) / norm(u(i, :));  % Unit vector in the direction of u
    for j = 1:size(H, 1)
        z(i, j) = H(j, :)* v(i, :)';  % Projection of H(j) onto v(i)
    end
     
    z_m = median(z(i, :));                 % Median of z
    c = 1 + 15 / (m-n);                      % Constant for MAD
    MAD = 1.4826 * c * median(abs(z(i, :) - z_m));  % Median Absolute Deviation (MAD)
     
    PS_matrix(i, :) = (abs(z(i, :) - z_m) / MAD)';  % Projection statistics for each row
end

% Maximum projection statistic for each row
PS = max(PS_matrix);
end
