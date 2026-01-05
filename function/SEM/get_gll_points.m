function [x, w] = get_gll_points(N)
    % COMPUTE_GLL_POINTS 计算一维Gauss-Lobatto-Legendre点和权重
    % 输入:
    %   N - 多项式阶数 (生成 N+1 个点)
    % 输出:
    %   x - GLL点坐标 (N+1 x 1 向量)
    %   w - 对应的积分权重 (N+1 x 1 向量)
    
    % 输入验证
    if ~isscalar(N) || N < 0 || floor(N) ~= N
        error('N 必须是非负整数');
    end
    
    % 初始化输出数组
    x = zeros(N+1, 1);
    w = zeros(N+1, 1);
    
    % 处理特殊情况
    if N == 0
        x = 0;
        w = 2;
        return;
    end
    
    % 设置端点
    x(1) = -1;
    x(end) = 1;
    w(1) = 2/(N*(N+1));
    w(end) = w(1);
    
    % 计算内部点 (N >= 1)
    if N >= 1
        if N == 1
            x(2) = 0;
            w(2) = 2 - 2*w(1);
        else
            % 使用牛顿法计算内部点
            m = N-1; % 内部点数量
            % 初始猜测使用 Chebyshev 点
            x_int = cos(pi*(1:m)/(m+1))';
            
            % 牛顿迭代
            tol = 1e-12;
            max_iter = 20;
            for iter = 1:max_iter
                [P, dP] = legendre_poly(N, x_int);
                dx = -P./dP;  % 牛顿步长
                x_int = x_int + dx;
                if norm(dx, inf) < tol
                    break;
                end
            end
            
            % 填充内部点
            x(2:end-1) = x_int;
            
            % 计算内部权重
            w(2:end-1) = 2./(N*(N+1)*(legendre_poly(N, x_int)).^2);
        end
    end
    
    % 确保对称性（消除数值误差）
    x = (x - x(end:-1:1))/2;
    
    % 嵌套的勒让德多项式函数
    function [P, dP] = legendre_poly(n, t)
        % 计算 n 阶勒让德多项式及其导数
        if n == 0
            P = ones(size(t));
            dP = zeros(size(t));
        elseif n == 1
            P = t;
            dP = ones(size(t));
        else
            P0 = ones(size(t));
            P1 = t;
            for k = 1:n-1
                P2 = ((2*k+1)*t.*P1 - k*P0)/(k+1);
                P0 = P1;
                P1 = P2;
            end
            P = P1;
            dP = n*(P0 - t.*P1)./(1-t.^2);
        end
    end
end
