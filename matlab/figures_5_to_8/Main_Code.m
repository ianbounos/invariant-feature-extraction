% Main code

with_and_without_Weights=false;

% withWeights=true;

% Generate_Data_new; % If commented, it should be run before.

Mx=mean(Xs,2); X=Xs-Mx;
Nx = sqrtm(X*X'/m_s); % Square root of the covariance of Xs.

X = Nx\X; % Normalized Xs.

Xtn=Nx\(Xt-Mx); % Xt normalized according to Xs.

%Ys_c=Ys-mean(Ys,2);
%Yt_c=Yt-mean(Yt,2);

% Regular least squares Y(X):



if(with_and_without_Weights)
    n_runs=2;
else
    n_runs=1;
end

Ys_mean=mean(Ys,2);
Ys_c=Ys-Ys_mean;

for j_run=1:n_runs

    if(j_run==1)
        withWeights=false;
    else
        withWeights=true;
    end

    if(withWeights)
        Xt_mean=X*diag(gammas)/sum(diag(gammas));
        Xts_c=X-Xt_mean;
        Xts_var=Xts_c*gammas*Xts_c';
        Xt_c=Xtn-Xt_mean;
        Yt_mean=Ys*diag(gammas)/sum(diag(gammas));
    else
        Xts_c=X;
        Xt_c=Xtn;
        Yt_mean=Ys_mean;
    end
    Yt_c=Yt-Yt_mean;

    var_s=trace(Ys_c*Ys_c'/(m_s-1));
    var_t=trace(Yt_c*Yt_c'/(m_t-1));

    YX = Ys_c*X'/m_s;
    if(withWeights)
        YXt= (Ys_c*gammas*Xts_c')/(Xts_var);
    else
        YXt=YX;
    end
    EXs = Ys_c - YX*X; % In sample regression error.
    MSEXs=trace(EXs*EXs'/m_s)/var_s; % In sample relative MSE.
    EXt = Yt_c - YXt*Xt_c; % In target regression error.
    MSEXt=trace(EXt*EXt'/m_t)/var_t; % In target relative MSE.

    % Our algorithm.

    d=3; %Number of components of W sought

    S_y = Bar_lin(Ss, Ys); % T(S, Y).
    S_y = sqrtm(S_y*S_y'/m_s)\S_y; % Normalized S_y.

    D = MatrixD(X,S_y);
    C = MatrixC(X,Ys);

    lambda_final=0.999;
    dl=lambda_final/500;
    lambdas=0:dl:lambda_final;

    nl=length(lambdas);

    for jl=1:nl

        lambda=lambdas(jl);

        H = MatrixH(C, D, lambda);

        [V, lam] = eig(H);
        [lam,I]=sort(real(diag(lam)),'descend');
        % Sorting is necessary
        % because Matlab seems to sort the eigenvalues in either direction.
        VV=V;
        for k=1:d_x
            V(:,k)=VV(:,I(k));
        end

        A=V(:,1:d);

        Ws=A'*X;

        Wt=A'*Xtn;

        % Regression.

        YW =Ys_c*Ws'/m_s;
        Wt_c=A'*Xt_c;
        Wts_c=A'*Xts_c;
        if(withWeights)
            Wts_var=A'*Xts_var*A;
            YWt=Ys_c*gammas*Wts_c'/(Wts_var);
        else
            YWt=YW;
        end

        Es = Ys_c - YW*Ws; % In sample regression error.
        MSEs(jl)=trace(Es*Es'/m_s)/var_s; % In sample relative MSE.

        Et = Yt_c - YWt*Wt_c; % In target regression error.
        MSEt(jl)=trace(Et*Et'/m_t)/var_t; % In sample relative MSE.

        %[lambda MSEs MSEt MSEXs MSEXt]

    end

    if(n_runs==1)

        figure(2)
        plot(lambdas,MSEs,'b')
        hold on
        plot(lambdas,MSEt,'r')
        plot(lambdas,MSEXs*ones(1,nl),'b:')
        plot(lambdas,MSEXt*ones(1,nl),'r:')
        hold off
        xlabel('\lambda')
        ylabel('Relative MSE')
        title('Blue: in sample, red: in target, dotted: using not W but the full X')

    else
        figure(2)
        if(j_run==1)
            plot(lambdas,MSEs,'b')
            hold on
            plot(lambdas,MSEt,'r')
            plot(lambdas,MSEXs*ones(1,nl),'b:')
            plot(lambdas,MSEXt*ones(1,nl),'r:')
        else
            %     plot(lambdas,MSEs,'m')
            plot(lambdas,MSEt,'m')
            %     plot(lambdas,MSEXs*ones(1,nl),'b:')
            plot(lambdas,MSEXt*ones(1,nl),'m:')
            hold off
            xlabel('\lambda')
            ylabel('Relative MSE')
            title('Magenta and blue: in sample with and without weights, red: in target, dotted: using not W but the full X')
        end

    end

end
