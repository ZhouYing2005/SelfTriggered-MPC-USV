%% 扩展的速度约束函数（包含lambda约束）
function [c, ceq] = velocity_constraints_with_lambda(x, x0, Np, Nc, vel_max, vel_min, lambda_min, lambda_max)
    % 输入参数:
    %   x: 扩展决策变量 [u(1:3Nc); lambda(1:3)]
    %   x0: 当前状态
    %   Np, Nc: 预测/控制时域
    %   vel_max, vel_min: 速度上下界
    %   lambda_min, lambda_max: lambda上下界
    
    ceq = [];  % 无等式约束
    c = [];    % 不等式约束（存储所有速度约束）
    
    % 解析决策变量
    u_seq = x(1:3*Nc);    
    lambda_vec = x(3*Nc+1:3*Nc+3);
    
    % ==== 第一部分：原有的速度约束 ====
    u_matrix = reshape(u_seq, 3, Nc);  % 解析控制序列
    x_current = x0;                    % 初始状态（位置+速度）

    % 预测未来Np步的状态，检查速度约束
    for k = 1:Np
        % 选择控制输入
        if k <= Nc
            tau = u_matrix(:, k);
        else
            tau = u_matrix(:, end);
        end
        
        % 预测下一步状态
        [pos_next, vel_next] = Modelfunc(x_current(1:3), x_current(4:6), tau, [0;0;0], 0);
        
        % 生成速度约束（转化为不等式约束 c <= 0）
        % 对于每个速度分量：vel_next(i) <= vel_max(i) 且 vel_next(i) >= vel_min(i)
        for i = 1:3
            c = [c; vel_next(i) - vel_max(i)];  % 上限约束：vel <= max
            c = [c; vel_min(i) - vel_next(i)];  % 下限约束：vel >= min
        end
        
        % 更新状态用于下一步预测
        x_current = [pos_next; vel_next];
    end
    
    % ==== 第二部分：lambda的约束 ====
    % lambda必须为正（保证稳定性）
    for i = 1:3
        c = [c; lambda_min - lambda_vec(i)];   % 下限约束：lambda >= lambda_min
        c = [c; lambda_vec(i) - lambda_max];   % 上限约束：lambda <= lambda_max
    end
end