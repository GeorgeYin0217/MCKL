function [filtered_points, filtered_weights, lambda_i] = adjust_GLLweights_2D(points, weights)
    % ADJUST_WEIGHTS_EXCLUDING_Q3 去除(1,1)点并重新分配权重
    % 输入:
    %   points - 二维插值点 (n_points × 2)
    %   weights - 二维点权重 (n_points × 1)
    % 输出:
    %   filtered_points - 去除(1,1)后的二维点坐标 (n_points_filtered × 2)
    %   filtered_weights - 重新分配后的权重 (n_points_filtered × 1)
    %   lambda_i - 修正系数向量 (N-1 × 1)

    % 计算一维方向上的点个数N
    n_points = size(points, 1);
    N = round(sqrt(n_points));
    if N^2 ~= n_points
        error('输入点数不是完美的平方数，无法确定一维方向点数N');
    end

    % 获取一维GLL点
    [X, ~] = get_GLL_nodes_weights(N, 1);

    % 检查X中是否包含x=1
    idx_N = find(abs(X - 1) < eps);
    if isempty(idx_N)
        error('GLL点中未找到x=1');
    end

    % 计算拉格朗日基函数在x=1处的导数
    h_prime_at_1 = zeros(N, 1);
    for i = 1:N
        h_prime_at_1(i) = lagrange_derivative_at_point(X, i, 1);
    end

    % 计算修正系数λ_i (i=1 to N-1)
    lambda_i = -h_prime_at_1(1:N-1) / (2 * h_prime_at_1(N));

    % 找到(1,1)点的索引
    is_Q3 = (abs(points(:, 1) - 1) < eps) & (abs(points(:, 2) - 1) < eps);
    idx_Q3 = find(is_Q3);
    if isempty(idx_Q3)
        error('未找到(1,1)点');
    end
    w_NN = weights(idx_Q3); % (1,1)点的权重

    % 排除(1,1)点
    filtered_points = points(~is_Q3, :);
    filtered_weights = weights(~is_Q3);

    % 分组：A组(x≠1且y≠1), B组(y=1且x≠1), C组(x=1且y≠1)
    is_B = (abs(filtered_points(:, 2) - 1) < eps) & (abs(filtered_points(:, 1) - 1) > eps);
    is_C = (abs(filtered_points(:, 1) - 1) < eps) & (abs(filtered_points(:, 2) - 1) > eps);
    is_A = ~is_B & ~is_C;

    % 调整B组和C组的权重
    for k = 1:size(filtered_points, 1)
        if is_B(k)
            % B组: y=1, x≠1
            xi = filtered_points(k, 1);
            % 找到xi在X中的索引
            [~, idx_i] = min(abs(X - xi));
            if idx_i == idx_N
                continue; % 跳过x=1的情况（已排除）
            end
            filtered_weights(k) = filtered_weights(k) + lambda_i(idx_i) * w_NN;
        elseif is_C(k)
            % C组: x=1, y≠1
            eta = filtered_points(k, 2);
            % 找到eta在X中的索引
            [~, idx_j] = min(abs(X - eta));
            if idx_j == idx_N
                continue; % 跳过y=1的情况（已排除）
            end
            filtered_weights(k) = filtered_weights(k) + lambda_i(idx_j) * w_NN;
        end
        % A组权重不变
    end
end

% 辅助函数：计算拉格朗日基函数在某点处的导数
function h_prime = lagrange_derivative_at_point(X, i, x_eval)
    N = length(X);
    h_prime = 0;
    for j = 1:N
        if j ~= i
            prod_term = 1;
            for k = 1:N
                if k ~= i && k ~= j
                    prod_term = prod_term * (x_eval - X(k)) / (X(i) - X(k));
                end
            end
            h_prime = h_prime + 1 / (X(i) - X(j)) * prod_term;
        end
    end
end