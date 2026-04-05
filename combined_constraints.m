function [c,ceq] = combined_constraints(u, x0, x_ref, Np, Nc, vel_max, vel_min, Q)
    % 原有速度约束
    [c_vel, ceq_vel] = velocity_constraints(u, x0, Np, Nc, vel_max, vel_min);

    % Lyapunov收缩约束
    alpha = 0.05;   % 收缩率，可调参数
    P = Q;          % Lyapunov矩阵（可换成LQR解）
    
    % 预测一步
    u_first = u(1:3);
    [pos_next, vel_next] = Modelfunc(x0(1:3), x0(4:6), u_first, [0;0;0], 0);
    x_next = [pos_next; vel_next];
    
    % Lyapunov函数
    V_now  = (x0(1:3)-x_ref)'*P*(x0(1:3)-x_ref);
    V_next = (x_next(1:3)-x_ref)'*P*(x_next(1:3)-x_ref);
    
    % 收缩条件：V_next - V_now <= -alpha*V_now保证每步“能量”减少至少alpha
    c_lya = V_next - (1-alpha)*V_now;

    % 滑膜
     % ==== 滑模约束 ====
    % 定义滑模面 s = C * e  ，这里C=I（单位阵），所以s=e（滑模变量就是位置误差）
    C = eye(3);  % 滑模面系数矩阵，可以先取单位阵
    e_now  = x0(1:3) - x_ref;
    e_next = x_next(1:3) - x_ref;
    s_now  = C * e_now; % 当前滑模变量
    s_next = C * e_next; % 下一步滑模变量

    % (2-30) 滑模条件: (s_next - s_now) .* sign(s_now) < 0
    c_sliding = (s_next - s_now) .* sign(s_now);

    % (2-31) 收敛条件: (s_next + s_now) .* sign(s_now) > 0
    c_converge = -(s_next + s_now) .* sign(s_now);  % 取负号，保证 c<=0 形式

    
    % 合并约束
    c   = [c_vel; c_lya];
%     c   = [c_vel; c_lya; c_sliding; c_converge]; %滑模约束
    ceq = ceq_vel;
end
