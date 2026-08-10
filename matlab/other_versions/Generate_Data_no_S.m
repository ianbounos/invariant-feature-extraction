% Generates data; X itself takes a dual role as S.

% Dimensions of things.

d_y = 2; d_z=2; dr_yz=min(d_y,d_z); d_x = 10; d_s=4;

m_s = 500; m_t = 500; % Number of observations in source and target.

% First, Y and Z, jointly Gaussian.

for e=["s" "t"] %Loop over environments.

    if e=="s"

        % Some random orthogonal matrices;

        Ay_yz = randn(d_y, dr_yz); [Ay_yz,~] = qr(Ay_yz,"econ");
        Az_yz = randn(d_z, dr_yz); [Az_yz,~] = qr(Az_yz,"econ");

        % Three individual Gaussian seeds:

        r_Y = randn(d_y,m_s); r_Z = randn(d_z, m_s);
        r_YZ = randn(dr_yz, m_s);

        % Choices of correlation-like coefficients between variables (can be made
        % more precise if desired.)

        c_yz=0.8; % These numbers must all be between 0 and 1.
        a_yz=sqrt(c_yz/(1-c_yz));

        Ys = r_Y + a_yz*Ay_yz*r_YZ;
        Zs = r_Z + a_yz*Az_yz*r_YZ;
%        Ss = r_S + a_ys*As_ys*r_YS + a_zs*As_zs*r_ZS;

        Ys=Ys-mean(Ys,2);

        Ys=sqrtm(Ys*Ys'/m_s)\Ys;
        Zs=sqrt(Zs*Zs'/m_s)\Zs;

    else

        Ay_yz = randn(d_y, dr_yz); [Ay_yz,~] = qr(Ay_yz,"econ");
        Az_yz = randn(d_z, dr_yz); [Az_yz,~] = qr(Az_yz,"econ");

        r_Y = randn(d_y,m_t); r_Z = randn(d_z, m_t);
        r_YZ = randn(dr_yz, m_t);

        c_yz=0.6;
        a_yz=sqrt(c_yz/(1-c_yz));

        Yt = r_Y + a_yz*Ay_yz*r_YZ;
        Zt = r_Z + a_yz*Az_yz*r_YZ;
        %       St = r_S + a_ys*As_ys*r_YS + a_zs*As_zs*r_ZS;

        Yt=Yt-mean(Yt,2);
        Yt=sqrtm(Yt*Yt'/m_t)\Yt;
        Zt=sqrtm(Zt*Zt'/m_t)\Zt;
    end

end

% Next X = ay*A_y Y + az*A_z Z + noise.

ay=0.5; az=8.3; % These coefficients quantify the relevance of y and z on x.

A_y = rand(d_x,d_y)-0.5;
A_z = rand(d_x,d_z)-0.5;

r_X = randn(d_x, m_s);
Xs = r_X + ay*A_y*Ys + az*A_z*Zs;

All_X_s=Xs;

S=Xs(1:d_s,:); Xs=Xs(d_s+1:d_x,:);

r_X = randn(d_x, m_t);
Xt = r_X + ay*A_y*Yt + az*A_z*Zt;

All_X_t=Xt;

Xt=Xt(d_s+1:d_x,:);
