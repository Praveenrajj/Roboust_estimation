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
clc
clear all
close all
rng('default') %for reproducibility
tic 

T = 40; %number of time steps to run for

F = [1 0 1 0; 0 1 0 1; 0 0 1 0.1; 0 0 -0.9 1]; 
H = [1 0 1 0 0 0 0 0; 0 1 0 1 0 0 0 0; 0 0 0 0 1 0 1 0; 0 0 0 0 0 1 0 1]';
[nm,ns]=size(H); %nm:= number of measurements/ ns:= number of states
W=eye(ns);
R=0.75*eye(nm);
initx=[0;0;1;1];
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
z(1,20)=-50;
z(1,21)=-65;
z(1,22)=-45;

%%
%Kalman Filter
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

%%
%Robust Kalman Filter
nextent = ns+nm;
x_rkf= zeros(ns, T);
V_rkf= zeros(ns, ns, T);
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
    PSi=projectionstatistics(Z);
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
        xhat(:,kk+1)=inv(A'*Q*A)*A'*Q*ypw;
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

%%
%Plot results
figure(1)
hold on
plot(x(1,:), x(2,:), 'k-');
plot(z(1,:), z(2,:), 'g*');
plot(x_kf(1,:), x_kf(2,:), 'rx:');
plot(x_rkf(1,:),x_rkf(2,:),'bx:');
hold off; xlabel('x'); ylabel('y');
legend('true value', 'measurement', 'standard KF', 'robust KF', 'Location','southwest')
legend('boxoff');ylim([-200 150]); xlim([-70 70]);
%print('graph1','-dmeta','-r300');

toc