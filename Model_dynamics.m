%% 欠驱动船的动力学模型 %%
function [du,dv,dr] = Model_dynamics(u,v,r,tau,w,noise)
    %% 对应的模型问题4
    m = 23.8; % 船体质量（kg）
    L = 1.255; % 船长（m）
    I_z = 1.7600; % 绕z轴转动惯量（kg·m?）
    x_g = 0.0460; % 重心位置（m）

    X_du = -2.000; % u方向的附加质量
    Y_dv = -10.0; % v方向的附加质量
    Y_dr = -0.0;
    N_dr = -1.0; % 艏摇方向的附加质量
    X_u = -0.7225; % u方向的线性阻尼
    X_auu = -1.32742;
    X_uuu = -5.8664;
    Y_v = -0.8612;
    Y_avv = -36.2832;
    Y_arv = -0.805;
    Y_r = 0.1079;
    Y_avr = -0.845;
    Y_arr = -3.450;
    N_v = 0.1052;
    N_avv = 5.0437;
    N_arv = 0.130;
    N_r = -1.900;
    N_avr = 0.080;
    N_arr = -0.750;
    N_dv = -0.0; 

    % m11 = m-X_du;
    % m22 = m-Y_dv;
    % m23 = m*x_g-Y_dr;
    % m32 = m*x_g-N_dv;
    % m33 = I_z-N_dr;
    % 
    % mt = (m23+m32)/2;

    %  少加这一项 有的模型中将X_uuu*u^2这一项去掉了  %
    % d11 = -X_u-X_auu*abs(u)-X_uuu*u^2;
    % d22 = -Y_v-Y_avv*abs(v)-Y_arv*abs(r);
    % d23 = -Y_r-Y_avr*abs(v)-Y_arr*abs(r);
    % d32 = -N_v-N_avv*abs(v)-N_arv*abs(r);
    % d33 = -N_r-N_avr*abs(v)-N_arr*abs(r);
    % 
    % Delta = m22*m33-m23*m32;
    % 
    % fu = (1/m11)*(m22*v*r+mt*r^2-d11*u);
    % fv = (1/Delta)*((m22*m23-m11*m23)*u*r+(m23*mt-m11*m33)*u*r+(d33*r+d32*v)*m23-(d23*r+d22*v)*m33);
    % fr = (1/Delta)*((m11*m22-m22^2)*u*v+(m11*m32-mt*m22)*u*r-(d33*r+d32*v)*m22+(d23*r+d22*v)*m32);
    % 
    % du = fu+tau(1)/m11+w(1);
    % dv = fv-(m23/Delta)*tau(3)+w(2);
    % dr = fr+(m22/Delta)*tau(3)+w(3);
    
    M_RB = zeros(3,3);  %刚体惯性矩阵
    M_A = zeros(3,3);   %附加质量
    C_RB = zeros(3,3);  %刚体科里奥利向心矩阵
    C_A = zeros(3,3);   %附加科里奥利向心矩阵
    D_L = zeros(3,3);   %线性阻尼项
    D_N = zeros(3,3);   %非线性阻尼项
    % 刚体质量矩阵 M_RB
    M_RB(1,1) = m;
    M_RB(2,2) = m;
    M_RB(2,3) = m*x_g;
    M_RB(3,2) = m*x_g;
    M_RB(3,3) = I_z;
    % 附加质量矩阵 M_A
    M_A(1,1) = X_du;
    M_A(2,2) = -Y_dv;
    M_A(2,3) = -Y_dr;
    M_A(3,2) = -N_dv;
    M_A(3,3) = -N_dr;
    % 总质量矩阵
    M = M_RB+M_A;
    % m11 = M(1,1);
    % m22 = M(2,2);
    % m33 = M(3,3);

    C_RB(1,3) = -m*(x_g*r+v);
    C_RB(2,3) = m*u;
    C_RB(3,1) = m*(x_g*r+v);
    C_RB(3,2) = -m*u;

    C_A(1,3) = Y_dv*v+0.5*(N_dv+Y_dr)*r;
    C_A(2,3) = -X_du *u;
    C_A(3,1) = -Y_dv*v+0.5*(N_dv+Y_dr)*r;
    C_A(3,2) = X_du *u;

    C = C_RB+C_A;

    D_L(1,1) = -X_u;
    D_L(2,2) = -Y_v;
    D_L(2,3) = -Y_r;
    D_L(3,2) = -N_v;
    D_L(3,3) = -N_r;

    D_N(1,1) = -X_auu*abs(u)-X_uuu*u^2;
    D_N(2,2) = -Y_avv*abs(v)-Y_arv*abs(r);
    D_N(2,3) = -Y_avr*abs(v)-Y_arr*abs(r);
    D_N(3,2) = -N_avv*abs(v)-N_arv*abs(r);
    D_N(3,3) = -N_avr*abs(v)-N_arr*abs(r);
    % 总阻尼矩阵
    D = D_L+D_N;
    % d11 = D(1,1);
    % d22 = D(2,2);
    % d33 = D(3,3);

    %噪声处理（参数不确定性处理）
    if noise == 1
        % 引入参数不确定性（M和D抖动）
        % 定义扰动强度（可根据需要调整，值越大抖动越剧烈）
        M_noise_amp = 0.1;  % M矩阵的扰动幅度（标称值的10%）
        D_noise_amp = 0.1;  % D矩阵的扰动幅度（标称值的10%）
        
        % 生成随机扰动矩阵（元素在[-1,1]之间波动）
        rand_M = 2*rand(3,3) - 1;  % 均匀分布随机矩阵（范围[-1,1]）
        rand_D = 2*rand(3,3) - 1;  % 均匀分布随机矩阵（范围[-1,1]）
    
        M = M .* (1 + M_noise_amp * rand_M);  % 惯性矩阵抖动
        D = D .* (1 + D_noise_amp * rand_D);  % 阻尼矩阵抖动
    
        M = (M + M')/2;
    end

    vel = [u, v, r]';

    % d_vel = M \ (tau - D * vel);
    d_vel = M \ (tau - D * vel - C * vel - w);

    du = d_vel(1);
    dv = d_vel(2);
    dr = d_vel(3);


end