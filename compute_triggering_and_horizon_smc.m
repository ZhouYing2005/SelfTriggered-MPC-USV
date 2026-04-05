%% 计算触发时间和预测水平更新
function [m, n] = compute_triggering_and_horizon_smc(e_seq, u_seq, Np, sigma, ~, ~, ~, ~, ~)
   
    error_norms = vecnorm(e_seq(1:2, :), 2, 1);  % 每列的二范数
    state_norm = error_norms(1);  % 当前误差

    % 计算误差趋势 (误差是否在减小)
    if size(error_norms, 2) > 1
        error_trend = mean(diff(error_norms));  % 误差变化率
    else
        error_trend = 0;
    end

    if size(error_norms, 2) > 2
        error_stability = std(error_norms);  % 误差波动程度
    else
        error_stability = 0;
    end

    % 触发间隔 m
    if state_norm > 5.0 %0.15
        m = 1;  % 远离目标时频繁触发
    elseif state_norm > 2.0 %0.08
        if error_trend < -0.2  % 误差快速减小
            m = 2;  % 可以稍微放松
        else
            m = 1;  % 保持频繁触发
        end
    elseif state_norm > 1.0  % 误差较小
        % 根据sigma和误差趋势调整
        if error_trend < -0.1  % 误差快速减小
            base_m = round(2.5 * sigma);  % 可以延长触发间隔
        else
            base_m = round(2 * sigma);
        end
        m = min(max(base_m, 2), round(Np * 0.4));
    elseif state_norm > 0.5  % 误差很小，接近轨迹
        if error_stability < 0.3 && abs(error_trend) < 0.05
            % 误差已稳定（波动小且变化慢）
            base_m = round(6 * sigma);  % 大幅延长触发间隔
        elseif error_trend < -0.05
            % 误差还在减小
            base_m = round(4 * sigma);
        else
            % 误差可能反弹
            base_m = round(3 * sigma);
        end
        m = min(max(base_m, 3), round(Np * 0.6));
        
    else  % 误差极小 (state_norm <= 0.5)
        if error_stability < 0.2 && abs(error_trend) < 0.03
            % 非常稳定，可以大幅减少触发
            base_m = round(8 * sigma);
        else
            base_m = round(5 * sigma);
        end
        m = min(max(base_m, 4), round(Np * 0.8));
    end

    % 预测步长调整 n
    if state_norm < 0.3  %0.06
        if error_stability < 0.2
            n = min(2, max(1, Np - 4));  % 减小到最小4步
        else
            n = min(2, max(1, Np - 5));
        end
        
    elseif state_norm < 0.8  % 较接近轨迹
        if error_trend < -0.1
            n = min(1, max(0, Np - 6));  % 误差减小时适度缩减
        else
            n = max(0, min(1, Np - 7));  % 保持较长预测
        end
        
    elseif state_norm < 2.0  % 中等距离
        n = max(0, min(1, Np - 8));  % 轻微减小
        
    else  % 远离轨迹
        n = 0;  % 保持或增加预测步长
    end

    % 保证边界合理
    m = max(1, min(m, Np));
    n = max(0, min(n, Np-3));
end

