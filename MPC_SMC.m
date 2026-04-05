%% 自适应滑模-MPC混合控制器
clc
clear
close all
global dt R_traj w

%% 圆形轨迹参数
R_traj = 15;
w = 0.1;
noise = 1;

%% 初始状态
pos = [0, 0, 0]';
vel = [0, 0, 0]';
vel_max = [2, 1, 0.5]';
vel_min = -vel_max;

%% 驱动力
tau_u = 0;
tau_v = 0;
tau_r = 0;
tau = [tau_u, tau_v, tau_r]';
%% 干扰力
wu = 0;
wv = 0;
wr = 0;

noise_amplitude = [10; 10; 10];%白噪声 *sin(wt)+2*rand(1)
disturb = [wu, wv, wr]';  % 干扰
%% MPC参数
Np = 10;            % 预测时域长度
Nc = 5;             % 控制时域长度
Q = diag([10000, 10000, 10000]);  % 状态误差权重（位置和航向权重均衡）
R = diag([0.1, 0.05, 0.1]); % 控制输入权重（允许较大驱动力）
u_max = [50; 50; 50];     % 控制输入上限
u_min = -u_max;  % 控制输入下限

%% 滑模控制参数
K_smc = diag([1, 1, 1]); % 滑模增益矩阵
saturation_delta = 0.01;
beta = 0.01;  % 切换控制平滑权重

% lambda优化参数
lambda_min = 0.1;      % lambda下界（必须>0保证稳定）
lambda_max = 5.0;      % lambda上界
lambda_init = [1; 1; 1];  % lambda初始值
alpha_lambda = 0.1;    % lambda在代价函数中的权重（可调）
                       % alpha越大，越倾向于减小lambda
                       % alpha越小，越重视跟踪性能

%% 仿真设置
tBegin = 0;
tFinal = 100;       % 总仿真时间
dt = 0.1;          % 时间步长
ts = tBegin:dt:tFinal;
times = length(ts)-1;

%% 预生成圆形参考轨迹（便于画图）
ref_x = R_traj * cos(w * ts);  % x坐标：R*cos(ωt)
ref_y = R_traj * sin(w * ts);  % y坐标：R*sin(ωt)
ref_psi = w * ts + pi/2;       % 航向角：切线方向（比位置角超前π/2）
ref_pos = [ref_x; ref_y; ref_psi];  % 参考轨迹矩阵（3×N）

%% 数据存储
pos_history = zeros(3, times+1);      % 实际位置
ref_history = zeros(3, times+1);      % 期望位置
vel_history = zeros(3, times+1);      % 实际速度
tau_history = zeros(3, times+1);      % 驱动力
tau_smc_history = zeros(3, times+1);  % 滑模控制输出的驱动力
error_history = zeros(3, times+1);    % 跟踪误差
time_history = zeros(1, times);       % 运行时间
sliding_surface = zeros(3, times+1);  % 滑模面值
lambda_history = zeros(3, times+1);   % 记录lambda变化
iea_history = zeros(3, 1);            %误差绝对值
cost_history = zeros(1, times);       % 记录总代价
distrub_history = zeros(3, times+1);  % 干扰力

trigger_history = zeros(1, times);    % 用于画触发时刻的记录
Np_history = zeros(1, times);         % 用于画预测区间随时间的变化

%% 自触发 MPC 相关变量
current_u_seq = [];      % MPC 计算得到的控制序列
seq_index = 1;           % 当前使用控制序列的索引
sigma = 0.8;             % 性能因子
trigger_timer = 0;  % 初始计数器
next_trigger_interval = 1;  % ★下次应该触发的间隔              % 初始触发间隔

%% 优化器初始设置
% 扩展决策变量：[u(3Nc维); lambda(3维)]
x0_opt = [zeros(3*Nc, 1); lambda_init];% 控制输入初始为0（静止状态）, λ初始为1（经验值）
error_prev = [];  % 上一时刻误差

%% 主循环
for ti = 1:times
    tic
    
    % 当前时刻和期望位置（用于计算期望位置）
    t_current = ti * dt;
    
    % 计算当前时刻的期望位置（圆形轨迹）
    e_x = R_traj * cos(w * t_current);
    e_y = R_traj * sin(w * t_current);
    e_psi = w * t_current + pi/2;
    e_psi = mod(e_psi + pi, 2*pi) - pi;

    e_pos = [e_x; e_y; e_psi];
    
    % 计算当前误差
    error_xy = e_pos(1:2) - pos(1:2);
    error_psi = e_pos(3) - pos(3);
    % 将角度误差映射到[-π, π]
    error_psi = mod(error_psi + pi, 2*pi) - pi;
    % 合并误差向量
    current_error = [error_xy; error_psi];
    % 更新误差积分历史
    iea_history = iea_history + abs(current_error) * dt;
    
    % 构建当前状态
    x_current = [pos; vel];

    %% ========== 自触发判断 ==========
    trigger_timer = trigger_timer + 1;  % 先累加计数器
    need_trigger = false;

    if trigger_timer >= next_trigger_interval || isempty(current_u_seq)
        need_trigger = true;
        trigger_timer = 0;  % 重置计数器
    end

    if need_trigger
        trigger_history(ti) = 1;

        % ========= 1. 求解 MPC（一次） =========
        options = optimoptions('fmincon', ...
            'Display','off','Algorithm','sqp');

        % 确保初值长度匹配当前Nc
        expected_length = 3*Nc + 3;  % 控制输入(3*Nc) + lambda(3)
        if length(x0_opt) ~= expected_length
            if length(x0_opt) > expected_length
                x0_opt = x0_opt(1:expected_length);  % 截断
            else
                x0_opt = [x0_opt; zeros(expected_length - length(x0_opt), 1)];  % 补零
            end
        end

        objective = @(x) mpc_smc_cost( ...
            x, x_current, e_pos, Np, Nc, Q, R, alpha_lambda, error_prev, dt);

        lb = [repmat(u_min, Nc, 1); repmat(lambda_min, 3, 1)];
        ub = [repmat(u_max, Nc, 1); repmat(lambda_max, 3, 1)];
        nonlcon = @(x) velocity_constraints_with_lambda( ...
            x, x_current, Np, Nc, vel_max, vel_min, lambda_min, lambda_max);

        [x_opt, cost_opt] = fmincon(objective, x0_opt, [], [], [], [], lb, ub, nonlcon, options);

        % ========= 2. 解析 MPC 输出 =========
        u_seq = reshape(x_opt(1:3*Nc), 3, Nc);
        lambda_opt = x_opt(3*Nc+1:3*Nc+3);
        lambda_diag = diag(abs(lambda_opt));  % 转为对角矩阵
        current_u_seq = u_seq;
        seq_index = 1;

        % ========= 3. 构造“预测误差轨迹” =========
        e_seq = zeros(3, Np+1);
        x_pred = pos;
        for k = 1:Np
            u_k = u_seq(:, min(k, Nc));
            x_pred = Modelfunc_simple(x_pred, u_k, dt); % 简化模型
            idx_ref = min(ti + k, size(ref_pos,2));
            e_seq(:,k) = ref_pos(:, idx_ref) - x_pred;
        end

        % ========= 4.  =========
        [m, n] = compute_triggering_and_horizon_smc( ...
            e_seq, u_seq, Np, sigma, 0, 0, 0, Q(1:2,1:2), R(1:2,1:2));

        % ========= 5. 更新预测区间 =========
        % m是本次触发后应该等待的步数(下次触发间隔)
        next_trigger_interval = m;
        Np = max(3, Np - n);
        Nc = max(1, round(Np/2));

        cost_history(ti) = cost_opt;


        u_seq_size = size(u_seq, 2);
        if u_seq_size > 1
            % 使用剩余控制序列作为初值，末尾补零
            u_remaining = reshape(u_seq(:, 2:end), [], 1);  % 展平为列向量
            n_remaining = length(u_remaining);
            n_needed = 3 * Nc - n_remaining;
            x0_opt = [u_remaining; zeros(n_needed, 1); lambda_opt];
        else
            % 控制序列只有1列，全部重新初始化
            x0_opt = [zeros(3*Nc, 1); lambda_opt];
        end

    else
        trigger_history(ti) = 0;
        cost_history(ti) = 0;  % 未触发,代价为0
    end
    u_eq = current_u_seq(:, seq_index);
    seq_index = seq_index + 1;
    Np_history(ti) = Np;

    % 优化初始猜测值更新
    if ti > 1
        x0_opt = [x_opt(4:end); zeros(3,1)];  % 移除第一个控制量，补零
    end
    
    
    % 使用优化得到的lambda计算滑模控制（简化处理，使用差分近似）
    if ti > 1
        error_derivative = (current_error - error_history(:, ti-1)) / dt;
    else
        error_derivative = zeros(3, 1);
    end
    
    % 计算滑模面（使用优化的lambda）s = de/dt + λe
    s = error_derivative + lambda_diag * current_error;
    sliding_surface(:, ti) = s;
    
    % 设计滑模控制律 u = u_eq + K·sat(s/δ)
    % 使用饱和函数代替符号函数，减小抖振
    sat_s = zeros(3, 1);
    for i = 1:3
        if abs(s(i)) <= saturation_delta
            sat_s(i) = s(i) / saturation_delta;
        else
            sat_s(i) = sign(s(i));
        end
    end
    
    % 滑模控制项
    u_s = K_smc * sat_s;
    
    % 最终控制输入：MPC输出（Ueq）+ 滑模控制项
    tau_smc = u_eq + u_s;
    % 限制控制输入在允许范围内
    tau_smc = min(max(tau_smc, u_min), u_max);
    
    % 数据记录
    pos_history(:, ti) = pos;
    ref_history(:, ti) = e_pos;
    vel_history(:, ti) = vel;
    tau_history(:, ti) = u_eq;           % 保存MPC输出的Ueq
    tau_smc_history(:, ti) = tau_smc;    % 保存滑模控制最终输出
    error_history(:, ti) = current_error;
    distrub_history(:, ti) = disturb;
    lambda_history(:, ti) = lambda_opt;  % 记录lambda
    cost_history(ti) = cost_opt;         % 记录代价
    time_history(ti) = toc;
   

    if exist('lambda_opt','var')
        lambda_history(:, ti) = lambda_opt;
    else
        lambda_history(:, ti) = lambda_init;
    end
    time_history(ti) = toc;

    error_prev = current_error;  % 更新误差历史
    
    % 更新干扰和状态
    disturb = noise_amplitude .* randn(3, 1); %干扰力
    [pos, vel] = Modelfunc(pos, vel, tau_smc, disturb, noise); %船舶状态（使用滑模控制输出）
    
    % 航向角处理
    pos(3) = rad2pipi(pos(3));
    if abs(pos(3) - e_psi) > pi
        a = floor(abs(pos(3) - e_psi) / pi);
        n = floor(abs((a - 1) / 2));
        if pos(3) > e_psi
            pos(3) = pos(3) - (n + 1) * 2 * pi;
        else
            pos(3) = pos(3) + (n + 1) * 2 * pi;
        end
    end
    
    % 显示进度
    if mod(ti, 10) == 0
        fprintf('时间: %.1f s | 误差: [x:%.2f m, y:%.2f m, psi:%.2f] | Lambda: [%.3f, %.3f, %.3f]\n', ...
            t_current, current_error(1), current_error(2), current_error(3), ...
            lambda_opt(1), lambda_opt(2), lambda_opt(3));
    end
end

%% 性能统计
total_triggers = sum(trigger_history);                 % 触发次数
triggered_times = time_history(trigger_history == 1); % 仅触发时刻的求解时间

avg_solve_time   = mean(triggered_times);   % 平均单次 MPC 求解时间
max_solve_time   = max(triggered_times);    % 最大单次 MPC 求解时间
total_solve_time = sum(triggered_times);    % 总 MPC 求解时间

fprintf('\n========== 自触发 MPC 计算性能 ==========\n');
fprintf('总仿真步数: %d\n', times);
fprintf('触发次数: %d (%.1f%% 采样时刻)\n', ...
        total_triggers, 100*total_triggers/times);
fprintf('平均 MPC 求解时间: %.4f s\n', avg_solve_time);
fprintf('最大 MPC 求解时间: %.4f s\n', max_solve_time);
fprintf('总 MPC 求解时间: %.2f s\n', total_solve_time);
fprintf('========================================\n');



%% 保存最终状态
pos_history(:, end) = pos;
ref_history(:, end) = e_pos;
vel_history(:, end) = vel;
tau_history(:, end) = u_eq;
tau_smc_history(:, end) = tau_smc;
error_history(:, end) = current_error;
lambda_history(:, end) = lambda_opt;
distrub_history(:, end) = disturb;

%% 性能评估
fprintf('\n========== 性能指标 ==========\n');
fprintf('IEA(x方向): %.2f m·s\n', iea_history(1));
fprintf('IEA(y方向): %.2f m·s\n', iea_history(2));
fprintf('IEA(航向角): %.2f rad·s\n', iea_history(3));
fprintf('平均Lambda(x): %.3f\n', mean(lambda_history(1, :)));
fprintf('平均Lambda(y): %.3f\n', mean(lambda_history(2, :)));
fprintf('平均Lambda(ψ): %.3f\n', mean(lambda_history(3, :)));
fprintf('平均总代价: %.2f\n', mean(cost_history));
%frintf('总触发次数: %d / %d (%.1f%%)\n', total_triggers, times, 100*total_triggers/times);
fprintf('平均预测步长: %.1f\n', mean(Np_history));
fprintf('==============================\n');

%% 绘图
draw_my_with_lambda(pos_history, ref_history, error_history, vel_history, ...
    tau_smc_history, distrub_history, lambda_history, cost_history, time_history, trigger_history, Np_history, ts, times);

%% 保存仿真结果
result.ts = ts;
result.pos_history = pos_history;
result.ref_history = ref_history;
result.error_history = error_history;
result.vel_history = vel_history;
result.tau_smc_history = tau_smc_history;
result.distrub_history = distrub_history;
result.lambda_history = lambda_history;
result.cost_history = cost_history;
result.time_history = time_history;
result.times = times;
result.trigger_history = trigger_history;
result.Np_history = Np_history;

% save('result_ST_LMPC_SMC.mat','result');
