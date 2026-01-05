function dN_numeric = 2D_shape_derivatives(N, point)
    % 计算单个标准单元点的形状函数偏导数矩阵
    % 输入：
    %   N     - 每个方向的插值点个数
    %   point - 1×2 向量，表示标准单元 [-1,1]×[-1,1] 上的插值点坐标 [xi, eta]
    % 输出：
    %   dN_numeric - (N*N)×2 矩阵，包含该点的形状函数偏导数值
    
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
    
    % 计算单个点的形状函数偏导数数值
    xi_val = point(1);
    eta_val = point(2);
    dN_numeric = dN_handle(xi_val, eta_val);
end