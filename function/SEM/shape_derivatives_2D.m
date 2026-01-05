function J_p = get_2D_jacobian(points, mapped_points)
    % COMPUTE_JACOBIAN_DETERMINANT 计算每个点的雅可比行列式值
    % 输入：
    %   points       - n×2 矩阵，表示标准单元 [-1,1]×[-1,1] 上的插值点坐标 [xi, eta]
    %   mapped_points - n×2 矩阵，表示物理单元上对应的点坐标 [x, y]
    % 输出：
    %   J_p          - n×1 向量，表示每个点的雅可比行列式值
    
    % 确定插值点个数 N（假设 points 的总数是 N^2）
    n_points = size(points, 1);
    N = sqrt(n_points);
    if floor(N) ~= N
        error('points 的数量必须是某个整数的平方');
    end
    
    % 验证输入尺寸匹配
    if size(mapped_points, 1) ~= n_points || size(mapped_points, 2) ~= 2
        error('mapped_points 必须与 points 有相同的行数且为 2 列');
    end
    
    % 启用符号运算工具箱
    syms xi eta
    
    % 定义参考坐标节点（均匀分布在 [-1,1] 上）
    xi_nodes = linspace(-1, 1, N);
    eta_nodes = linspace(-1, 1, N);
    
    % 计算一维拉格朗日基函数（xi 方向）
    Lxi = sym(zeros(1, N));
    for i = 1:N
        num = 1; den = 1;
        for j = 1:N
            if j ~= i
                num = num * (xi - xi_nodes(j));
                den = den * (xi_nodes(i) - xi_nodes(j));
            end
        end
        Lxi(i) = num / den;
    end
    
    % 计算 xi 方向导数
    dLxi = diff(Lxi, xi);
    
    % 计算一维拉格朗日基函数（eta 方向）
    Leta = sym(zeros(1, N));
    for i = 1:N
        num = 1; den = 1;
        for j = 1:N
            if j ~= i
                num = num * (eta - eta_nodes(j));
                den = den * (eta_nodes(i) - eta_nodes(j));
            end
        end
        Leta(i) = num / den;
    end
    
    % 计算 eta 方向导数
    dLeta = diff(Leta, eta);
    
    % 张量积构造二维偏导数矩阵
    dN = sym(zeros(N*N, 2));
    for i = 1:N    % xi 方向索引
        for j = 1:N % eta 方向索引
            idx = (j-1)*N + i; % 按 eta 变化最快顺序（列优先）
            dN(idx, 1) = dLxi(i) * Leta(j); % dN/dxi
            dN(idx, 2) = Lxi(i) * dLeta(j); % dN/deta
        end
    end
    
    % 转换为句柄函数
    dN_handle = matlabFunction(dN, 'Vars', [xi, eta]);
    
    % 初始化输出
    J_p = zeros(n_points, 1);
    
    % 计算每个点的雅可比行列式
    for p = 1:n_points
        % 获取参考坐标
        xi_val = points(p, 1);
        eta_val = points(p, 2);
        % 计算形状函数偏导数数值
        dN_numeric = dN_handle(xi_val, eta_val);
        J_p(p) = det(dN_numeric'*mapped_points);
    end
end