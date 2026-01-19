%Robust Kalman Filterclear
clc

% Generate AR process
t=100;
q=randn(t,1);   % col vec
s=zeros(t,1);   % col vec
s(1:3)=q(1:3);
s_orig(1:3,1)=s(1:3);
A=[.1,.2,.1]; %[a3 a2 a1] .. row vector
for i=4:t
    s_orig(i,1)=A*s(i-3:i-1);     % original smooth AR3
    s(i)=A*s(i-3:i-1)+q(i);     % with noise
end

% Define variables
F=[0,1,0;0,0,1;A];
H=[0,0,1];
Ht=[H;eye(3)];
w=randn(t,1);
e=randn(t,1);

% Initialization for sigma matrices
% Start at k=2, with xk = [s2 s3 s4] and xk-1 = [s1 s2 s3]
Sigma(:,:,1) = eye(3);
Sigma(:,:,2) = eye(3);

% Initialization for vectors
xpred(:,1)=s(1:3);
zt(:,1)=[s(3);xpred(:,1)];
xfilt(:,1) = xpred(:,1);

xpred(:,2)=F*xfilt(:,1);
zt(:,2)=[s(4);xpred(:,2)];
xfilt(:,2) = xpred(:,2);

for k=3:t-2
    SigmaP(:,:,k+2) = F*F*F*Sigma(:,:,k-1)*F*F*F + F*F*w(k-2:k)*w(k-2:k)'*F*F + F*w(k-1:k+1)*w(k-1:k+1)'*F + w(k:k+2)*w(k:k+2)';
    Rt(:,:,k) = horzcat([cov(e); zeros(3,1)] , [zeros(1,3);SigmaP(:,:,k+2)]);
    Rthalf(:,:,k) = sqrtm(Rt(:,:,k));
    Rthalfinv(:,:,k) = inv(Rthalf(:,:,k));

    xpred(:,k) = F*xfilt(:,k-1);      %pred using F * prev filtered state
    zt(:,k) = Rthalfinv(:,:,k)*[s(k+2);xpred(:,k)];      %ztilda = [new obs + predicted signal values]
    
    Ak=Rthalfinv(:,:,k)*Ht;
    
    Q=eye(4);
    
    Sigma(:,:,k+2)=inv(Ak'*inv(Q)*Ak);
    Hatmat = Sigma(:,:,k+2)*Ak'*inv(Q);
    xfilt(:,k) = Hatmat*zt(:,k);
end

% Compute projection statistics for robust weight matrix
%rlength = 4;
%for i=1:t-rlength+1
%    sar(i,:) = s(i:i+rlength-1)';
%end
%sps = projstats(sar);

%figure;
%hold on;
%plot(s,'b');
%plot(sps,'r');
%legend('Original AR Process', 'Associated PS');

figure;
hold on;
plot([0;s]);
plot(s_orig,'k');
legend('Noisy AR','Original AR');

figure;
hold on;
plot(1*[s(1),s(2),s(3),real(xfilt(3,:))]);
plot(s_orig,'k');
legend('KF Processed','Original AR');

