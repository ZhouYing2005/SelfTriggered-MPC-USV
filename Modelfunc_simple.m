function x_next = Modelfunc_simple(x, u, dt)

    psi = x(3);

    % === 已有的运动学模型 ===
    [dx, dy, dpsi] = Model_kinetics(psi, u(1), u(2), u(3));

    % === Euler 积分 ===
    x_next = x + dt * [dx; dy; dpsi];

    % 航向角归一化
    x_next(3) = mod(x_next(3)+pi, 2*pi) - pi;
end
