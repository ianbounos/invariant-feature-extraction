% Generates data

% Dimensions of things.

d_y = 2; d_z=2; d_s=4; dr_yz=min(d_y,d_z); dr_ys=min(d_y,d_s); dr_zs=min(d_z,d_s); d_x = 10;

m_s = 5000; m_t = 500; % Number of observations in source and target.

alpha=0.0; % Similarity between the distributions in sample and target.

% First, Y, Z and S, jointly Gaussian.

for e=["s" "t"] %Loop over environments.

    if e=="s"

        % Some random orthogonal matrices;

        Ay_yz = randn(d_y, dr_yz); [Ay_yz,~] = qr(Ay_yz,"econ");
        Az_yz = randn(d_z, dr_yz); [Az_yz,~] = qr(Az_yz,"econ");

        Ay_ys = randn(d_y, dr_ys); [Ay_ys,~] = qr(Ay_ys,"econ");
        As_ys = randn(d_s, dr_ys); [As_ys,~] = qr(As_ys,"econ");

        Az_zs = randn(d_z, dr_zs); [Az_zs,~] = qr(Az_zs,"econ");
        As_zs = randn(d_s, dr_zs); [As_zs,~] = qr(As_zs,"econ");

        % Six individual Gaussian seeds:

        r_Y = randn(d_y,m_s); r_Z = randn(d_z, m_s); r_S = randn(d_s, m_s);
        r_YZ = randn(dr_yz, m_s); r_YS = randn(dr_ys, m_s); r_ZS = randn(dr_zs, m_s);

        % Choices of correlation-like coefficients between variables (can be made
        % more precise if desired.)

        c_yz=0.8; c_ys=0.1; c_zs=0.7; % These numbers must all be between 0 and 1.
        a_yz=sqrt(c_yz/(1-c_yz)); a_ys=sqrt(c_ys/(1-c_ys)); a_zs=sqrt(c_zs/(1-c_zs));

        Ys = r_Y + a_yz*Ay_yz*r_YZ + a_ys*Ay_ys*r_YS;
        Zs = r_Z + a_yz*Az_yz*r_YZ + a_zs*Az_zs*r_ZS;
        Ss = r_S + a_ys*As_ys*r_YS + a_zs*As_zs*r_ZS;

        Ys_mean=mean(Ys,2);

        Ys=Ys-Ys_mean;

        varY_s = Ys*Ys'/(m_s-1);

        Ys=sqrtm(varY_s)\Ys;
        Zs=sqrt(Zs*Zs'/(m_s-1))\Zs;

    else

        Ay_yz = alpha*Ay_yz + (1-alpha)*randn(d_y, dr_yz); [Ay_yz,~] = qr(Ay_yz,"econ");
        Az_yz = alpha*Az_yz + (1-alpha)*randn(d_z, dr_yz); [Az_yz,~] = qr(Az_yz,"econ");

        Ay_ys = alpha*Ay_ys+ (1-alpha)*randn(d_y, dr_ys); [Ay_ys,~] = qr(Ay_ys,"econ");
        As_ys = alpha*As_ys+ (1-alpha)*randn(d_s, dr_ys); [As_ys,~] = qr(As_ys,"econ");

        Az_zs = randn(d_z, dr_zs); [Az_zs,~] = qr(Az_zs,"econ");
        As_zs = randn(d_s, dr_zs); [As_zs,~] = qr(As_zs,"econ");

        r_Y = randn(d_y,m_t); r_Z = randn(d_z, m_t); r_S = randn(d_s, m_t);
        r_YZ = randn(dr_yz, m_t); r_YS = randn(dr_ys, m_t); r_ZS = randn(dr_zs, m_t);

        c_yz=alpha*c_yz+(1-alpha)*0.6; c_ys=alpha*c_ys+(1-alpha)*0.3; c_zs=alpha*c_zs+(1-alpha)*0.4;
        a_yz=sqrt(c_yz/(1-c_yz)); a_ys=sqrt(c_ys/(1-c_ys)); a_zs=sqrt(c_zs/(1-c_zs));

        Yt = r_Y + a_yz*Ay_yz*r_YZ + a_ys*Ay_ys*r_YS;
        Zt = r_Z + a_yz*Az_yz*r_YZ + a_zs*Az_zs*r_ZS;
        %       St = r_S + a_ys*As_ys*r_YS + a_zs*As_zs*r_ZS;

        % Yt=Yt-Ys_mean;
        % Yt=sqrtm(varY_s)\Yt;

        Yt=Yt-mean(Yt,2);
        Yt=sqrtm(Yt*Yt'/(m_t-1))\Yt;
        Zt=sqrtm(Zt*Zt'/(m_t-1))\Zt;
    end

end

% Next X = ay*A_y Y + az*A_z Z + noise.

ay=1.5; az=4.3; % These coefficients quantify the relevance of y and z on x.

A_y = rand(d_x,d_y)-0.5;
A_z = rand(d_x,d_z)-0.5;

r_X = randn(d_x, m_s);
Xs = r_X + ay*A_y*Ys + az*A_z*Zs;

r_X = randn(d_x, m_t);
Xt = r_X + ay*A_y*Yt + az*A_z*Zt;
