%% MPC-滑模联合代价函数（包含lambda优化）
function cost = mpc_smc_cost(x, x0, e_pos, Np, Nc, Q, R, alpha_lambda, error_prev, dt)
    % 输入参数:
    %   x: 扩展决策变量 [u(1:3Nc); lambda(1:3)]
    %   x0: 当前状态 [pos; vel]
    %   e_pos: 期望位置 [x; y; psi]
    %   Np, Nc: 预测/控制时域
    %   Q, R: MPC权重矩阵
    %   alpha_lambda: lambda惩罚权重
    %   error_prev: 上一时刻误差（用于计算导数）
    %   dt: 时间步长
    
    % 解析决策变量
    u_seq = x(1:3*Nc);                    % 控制序列
    lambda_vec = x(3*Nc+1:3*Nc+3);        % lambda参数
    lambda_diag = diag(abs(lambda_vec));  % 转为对角矩阵，取绝对值保证正
    
    % ==== 第一部分：MPC跟踪代价 ====
    cost_mpc = 0;
    u_matrix = reshape(u_seq, 3, Nc); % 控制序列（3×Nc）
    x_current = x0;                   % 初始状态（当前位置和速度）
    
     % 预测未来Np步的状态，并计算与参考轨迹的误差
    for k = 1:Np
        % 选择控制输入
        if k <= Nc
            tau = u_matrix(:, k);
        else
            tau = u_matrix(:, end);
        end
        
        % 提取当前预测状态
        pos = x_current(1:3);
        vel = x_current(4:6);
        
        % 计算误差
        error_xy = e_pos(1:2) - pos(1:2); % x,y误差
        error_psi = e_pos(3) - pos(3);    % 角度误差
        error_psi = mod(error_psi + pi, 2*pi) - pi;
        error = [error_xy; error_psi];
        
        % 累积MPC代价
        cost_mpc = cost_mpc + error' * Q * error;  % 状态误差成本
        
        if k <= Nc
            cost_mpc = cost_mpc + tau' * R * tau;  % 控制输入成本
        end
        
        % 预测下一步状态
        [pos_next, vel_next] = Modelfunc(pos, vel, tau, [0;0;0], 0);
        x_current = [pos_next; vel_next];  % 更新状态
    end
    
    % ==== 第二部分：滑模切换控制代价（基于当前误差估算）====
    % 计算当前误差和导数
    current_error = e_pos - x0(1:3);  %x,y,角度误差
    current_error(3) = mod(current_error(3) + pi, 2*pi) - pi; % 将角度误差映射到[-π, π]
    
    if isempty(error_prev)
        error_derivative = zeros(3,1);
    else
        error_derivative = (current_error - error_prev) / dt;
    end
    
    % 计算滑模面
    s = error_derivative + lambda_diag * current_error;
    
    % 估算切换控制的"剧烈程度"（用L2范数）
    cost_switching = norm(s)^2;  % s越大，切换控制越剧烈
    
    % ==== 第三部分：lambda惩罚项 ====
    % 直接惩罚lambda的大小
    cost_lambda = sum(lambda_vec.^2);  % 或用 norm(lambda_vec)^2
    
    % ==== 组合总代价 ====
    % alpha_lambda: 调节lambda相对于跟踪性能的权重
    % 典型值：alpha_lambda = 0.01 ~ 1, beta = 0.001 ~ 0.1
    % cost = cost_mpc + alpha_lambda * cost_lambda;
    
    % 可选：也可以加入切换控制代价
     beta = 0.01;  % 可以作为输入参数
     cost = cost_mpc + alpha_lambda * cost_lambda + beta * cost_switching;
    
    % 确保返回标量
    if ~isscalar(cost)
        error('代价函数返回值不是标量！');
    end
end