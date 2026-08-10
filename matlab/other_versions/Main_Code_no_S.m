% Main code

Generate_Data_no_S;

Mx=mean(Xs,2); X=Xs-Mx;
Nx = sqrtm(X*X'/m_s); % Square root of the covariance of Xs.

MxAll=mean(All_X_s,2); All_X_s=All_X_s-MxAll;
NxAll=sqrtm(All_X_s*All_X_s'/m_s);

X = Nx\X; % Normalized Xs.
All_X_s=NxAll\All_X_s;


Xtn=Nx\(Xt-Mx); % Xt normalized accordiong to Xs.
All_X_t=NxAll\(All_X_t-MxAll);

% Regular least squares Y(X):

YX = Ys*All_X_s'/m_s;
EXs = Ys - YX*All_X_s; % In sample regression error.
MSEXs=trace(EXs*EXs'/m_s)/trace(Ys*Ys'/m_s); % In sample relative MSE.
EXt = Yt - YX*All_X_t; % In target regression error.
MSEXt=trace(EXt*EXt'/m_t)/trace(Yt*Yt'/m_t); % In target relative MSE.

% Our algorithm.

d=2; %Number of components of W sought

S_y = Bar_lin(S, Ys); % T(S, Y) (Some components of X act as surrogate for S.)
S_y = sqrtm(S_y*S_y'/m_s)\S_y; % Normalized S_y.

D = MatrixD(X,S_y);
C = MatrixC(X,Ys);

lambdas=0:0.01:0.99;

nl=length(lambdas);

for jl=1:nl

    lambda=lambdas(jl);

    H = MatrixH(C, D, lambda);

    [V, lam] = eig(H);
    [lam,I]=sort(real(diag(lam)),'descend');
    % Soring is necessary
    % because Matlab seems to sort the eigenvalues in either direction.
    VV=V;
    for k=1:d_x-d_s
        V(:,k)=VV(:,I(k));
    end

    A=V(:,1:d);

    Ws=A'*X;

    Wt=A'*Xtn;

    % Regression.

    % Old version: regress Y(W):

    YW =Ys*Ws'/m_s; % Then Y ~ YW*Ws.

    Es = Ys - YW*Ws; % In sample regression error.
    MSEs(jl)=trace(Es*Es'/m_s)/trace(Ys*Ys'/m_s); % In sample relative MSE.

    Et = Yt - YW*Wt; % In target regression error.
    MSEt(jl)=trace(Et*Et'/m_t)/trace(Yt*Yt'/m_t); % In sample relative MSE.

    %[lambda MSEs MSEt MSEXs MSEXt]

end

% New version: regress W(Y).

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
