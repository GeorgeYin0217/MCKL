function [x, w] = get_GLL_nodes_weights_1D(N)
% 获取一维GLL插值点及其积分权重,N表示阶数,产生N+1个点
    if N == 1
        x = [-1; 1];
        w = [1; 1];
        return
    end

    % 构造三对角矩阵
    beta = zeros(N-2, 1);
    for j = 1:N-2
        beta(j) = sqrt((j*(j+2))/((2*j+1)*(2*j+3)));
    end

    % 创建对称三对角矩阵
    matrix = diag(beta, 1) + diag(beta, -1);

    % 计算特征值（内部节点）
    eigenvalues = eig(matrix);

    % 合并端点和内部节点，并排序
    x = sort([-1; 1; eigenvalues]);

    % 计算权重
    Pn_vals = legendre_poly(N, x);
    w = 2 ./ (N*(N+1) * (Pn_vals).^2);
end

function Pn = legendre_poly(n, x)
    if n == 0
        Pn = ones(size(x));
    elseif n == 1
        Pn = x;
    else
        P_prev_prev = ones(size(x));
        P_prev = x;
        for k = 1:n-1
            P_current = ((2*k + 1)*x .* P_prev - k * P_prev_prev) / (k + 1);
            P_prev_prev = P_prev;
            P_prev = P_current;
        end
        Pn = P_prev;
    end
end