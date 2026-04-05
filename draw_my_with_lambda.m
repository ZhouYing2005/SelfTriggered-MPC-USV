function draw_my_with_lambda(pos_history, ref_history, error_history, vel_history, ...
    tau_smc_history,  distrub_history, lambda_history, cost_history, time_history, trigger_history, Np_history, ts, times)
    

    %% 子图1：轨迹跟踪
    figure(1)
    plot(ref_history(1, :), ref_history(2, :), 'k--', 'LineWidth', 2); hold on;
    plot(pos_history(1, :), pos_history(2, :), 'r-', 'LineWidth', 1.5);
    plot(pos_history(1, 1), pos_history(2, 1), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
    plot(pos_history(1, end), pos_history(2, end), 'rs', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
    xlabel('X (m)'); ylabel('Y (m)');
    title('Trajectory tracking');
    legend('Reference trajectory', 'Actual trajectory', 'Start', 'Final', 'Location', 'best');
    grid on; axis equal;

    %% 子图2：位置误差
    figure(2)
    subplot(2, 1, 1);
    plot(ts(1:times), error_history(1, 1:times), 'r-', 'LineWidth', 1.5); hold on;
    plot(ts(1:times), error_history(2, 1:times), 'b-', 'LineWidth', 1.5);
    xlabel('Time (s)'); ylabel('Position error (m)');
    title('Position error');
    legend('e_x', 'e_y', 'Location', 'best');
    grid on;  
    subplot(2, 1, 2);
    plot(ts(1:times), rad2deg(error_history(3, 1:times)), 'g-', 'LineWidth', 1.5);
    xlabel('Time (s)'); ylabel('Heading error (deg)');
    title('Heading error');
    grid on;
    %% 子图3：跟踪误差曲线
    figure(3)
    subplot(3,1,1)
    plot(ts(1:times), error_history(1, 1:times), 'k', 'LineWidth', 1.5);
    ylabel('X error (m)');
    grid on;
    
    subplot(3,1,2)
    plot(ts(1:times), error_history(2, 1:times), 'k', 'LineWidth', 1.5);
    ylabel('Y error (m)');
    grid on;
    
    subplot(3,1,3)
    plot(ts(1:times), error_history(3, 1:times), 'k', 'LineWidth', 1.5);
    ylabel('Heading error (rad)');
    xlabel('Time (s)');
    grid on;
    sgtitle('Tracking error');
    %% 子图4：速度
    figure(4)
    subplot(3,1,1)
    plot(ts(1:times), vel_history(1, 1:times), 'r', 'LineWidth', 1.5);
    ylabel('Surge velocity (m/s)');
    grid on;
    
    subplot(3,1,2)
    plot(ts(1:times), vel_history(2, 1:times), 'r', 'LineWidth', 1.5);
    ylabel('Sway velocity (m/s)');
    grid on;
    
    subplot(3,1,3)
    plot(ts(1:times), vel_history(3, 1:times), 'r', 'LineWidth', 1.5);
    ylabel('Yaw rate (°/s)');
    xlabel('Time (s)');
    grid on;
    sgtitle('System velocities and yaw rate');
    %% 子图5：控制输入
    figure(5)
    plot(ts(1:times), tau_smc_history(1, 1:times), 'r-', 'LineWidth', 1.5); hold on;
    plot(ts(1:times), tau_smc_history(2, 1:times), 'b-', 'LineWidth', 1.5);
    plot(ts(1:times), tau_smc_history(3, 1:times), 'g-', 'LineWidth', 1.5);
    xlabel('Time (s)'); ylabel('Control force (N/Nm)');
    title('Control input');
    legend('\tau_x', '\tau_y', '\tau_\psi', 'Location', 'best');
    grid on;
    

    %% 子图6：计算时间
    figure(9)
    plot(1:times, time_history * 1000, '.-', 'LineWidth', 1.5);
    title('Computation time per control step');
    xlabel('Iteration');
    ylabel('Computation time (ms)');
    ylim([0 2000]);
    grid on;

   %% Fig.10 Triggering instants and adaptive prediction horizon
    figure('Name','Fig.10 Triggering Times and Horizon','NumberTitle','off');

%% -------- (a) Triggering instants (scatter style) --------
    subplot(2,1,1); hold on; box on;

    trigger_steps = find(trigger_history == 1);

    trigger_steps = trigger_steps(trigger_steps <= 100);

    sigma_dummy = 1;

    scatter(trigger_steps, sigma_dummy * ones(size(trigger_steps)), ...
    50, 'filled');

    xlabel('Triggering Step');
    ylabel('\sigma');
    xlim([0 100]);
    ylim([0.5 1.5]);
    set(gca,'YTick',sigma_dummy,'YTickLabel',{'Proposed MPC'});
    title('Fig. 3(a) Triggering Instants');
    grid on;

%% -------- (b) Prediction horizon vs time --------
    subplot(2,1,2); hold on; box on;

    steps = 0:times-1;
    steps = steps(steps <= 100);
    Nhist = Np_history(1:length(steps));

    plot(steps, Nhist, '--', 'LineWidth', 1.5);

    xlabel('Time step');
    ylabel('Prediction Horizon N');
    xlim([0 100]);
    title('Fig. 3(b) Prediction Horizon');
    grid on;
end