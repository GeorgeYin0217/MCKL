function [X, W] = get_GLL_nodes_weights(N, dim)
% 获取多维GLL插值点及其积分权重
% 输入：N - 一维方向上的N个点，dim - 维度
% 输出：X - GLL点坐标矩阵（每列是一个点的坐标），W - 对应权重向量

    % 首先获取一维GLL点和权重
    [x, w] = get_GLL_nodes_weights_1D(N-1);
    n_points = N ; % 每个方向的点数

    % 根据维度生成张量积网格
    switch dim
        case 1
            X = x; % 一维直接返回
            W = w;
        case 2
            [X1, X2] = meshgrid(x, x); % 二维网格
            W1 = w * w'; % 二维权重张量积
            % 转换为列向量形式
            X = [X1(:)'; X2(:)'];
            W = W1(:);
        case 3
            [X1, X2, X3] = meshgrid(x, x, x); % 三维网格
            W1 = w * w' * w'; % 三维权重张量积（需要转换为三维数组）
            % 转换为列向量形式
            X = [X1(:)'; X2(:)'; X3(:)'];
            W = W1(:);
        otherwise
            % 通用多维情况
            coords = cell(1, dim);
            weights = cell(1, dim);
            for d = 1:dim
                coords{d} = x;
                weights{d} = w;
            end
            % 使用ndims和meshgrid的动态扩展
            [coords{:}] = ndims_meshgrid(coords{:});
            X = zeros(dim, n_points^dim);
            for d = 1:dim
                X(d, :) = coords{d}(:)';
            end
            % 计算多维权重
            W = ones(n_points^dim, 1);
            for d = 1:dim
                W = W .* reshape(weights{d}(coords{d}(:)), [], 1);
            end
    end
end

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
% 计算勒让德多项式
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

function varargout = ndims_meshgrid(varargin)
% 动态多维meshgrid
    n = nargin;
    varargout = cell(1, n);
    [varargout{:}] = meshgrid(varargin{:});
    % 对于三维以上，调整输出顺序以匹配MATLAB约定
    if n > 2
        varargout = varargout([2, 1, 3:end]);
    end
end