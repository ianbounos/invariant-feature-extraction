% Main code

% Generate_Data; % If commented, it should be run before.

Mx=mean(Xs,2); X=Xs-Mx;

Nx = sqrtm(X*X'/m_s); % Square root of the covariance of Xs.
X = Nx\X; % Normalized Xs.

Xtn=Nx\(Xt-Mx); % Xt normalized accordiong to Xs.

% Xtn=Xt-Mx; % Xt centered accordiong to Xs.

% Regular least squares Y(X):

YX = Ys*X'/(X*X');
EXs = Ys - YX*X; % In sample regression error.
MSEXs=trace(EXs*EXs'/m_s)/trace(Ys*Ys'/m_s); % In sample relative MSE.
EXt = Yt - YX*Xtn; % In target regression error.
MSEXt=trace(EXt*EXt'/m_t)/trace(Yt*Yt'/m_t); % In target relative MSE.

% Our algorithm.

d=2; %Number of components of W sought

S_y = Bar_lin(Ss, Ys); % T(S, Y).
S_y = sqrtm(S_y*S_y'/m_s)\S_y; % Normalized S_y.

M = MatrixM(X,S_y);
K = MatrixK(X,Ys);

lambda_final=0.999;
dl=lambda_final/100;
lambdas=0:dl:lambda_final;

nl=length(lambdas);

for jl=1:nl

    lambda=lambdas(jl);

    H = MatrixH_new(K, M, lambda);

    [V, lam] = eig(H);
    [lam,I]=sort(real(diag(lam)),'descend');
    % Soring is necessary
    % because Matlab seems to sort the eigenvalues in either direction.
    VV=V;
    for k=1:d_x
        V(:,k)=VV(:,I(k));
    end

    A=V(:,1:d);

    Ws=A'*X;

    Wt=A'*Xtn;

    % Regression.

    % Regress Y(W):

    YW =Ys*Ws'/(Ws*Ws'); % Then Y ~ YW*Ws.

    Es = Ys - YW*Ws; % In sample regression error.
    MSEs(jl)=trace(Es*Es'/m_s)/trace(Ys*Ys'/m_s); % In sample relative MSE.

    Et = Yt - YW*Wt; % In target regression error.
    MSEt(jl)=trace(Et*Et'/m_t)/trace(Yt*Yt'/m_t); % In sample relative MSE.

    %[lambda MSEs MSEt MSEXs MSEXt]

end

figure(1)
plot(lambdas,MSEs,'b')
hold on
plot(lambdas,MSEt,'r')
plot(lambdas,MSEXs*ones(1,nl),'b:')
plot(lambdas,MSEXt*ones(1,nl),'r:')
hold off
xlabel('\lambda')
ylabel('Relative MSE')
title('Blue: in sample, red: in target, dotted: using not W but the full X')
