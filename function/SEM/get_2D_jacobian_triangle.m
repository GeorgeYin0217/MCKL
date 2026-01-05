function J_p = get_2D_jacobian_triangle(filtered_points, mapped_points, gamma_i)
    % GET_2D_JACOBIAN_TRIANGLE 计算每个点的雅可比行列式值（修正后）
    % 输入：
    %   filtered_points       - (n_points_filtered)×2 矩阵，表示标准单元 [-1,1]×[-1,1] 上的插值点坐标 [xi, eta]（已去除(1,1)）
    %   mapped_points - (n_points_filtered)×2 矩阵，表示物理单元上对应的点坐标 [x, y]
    %   gamma_i      - (N-1)×1 向量，修正系数
    % 输出：
    %   J_p          - (n_points_filtered)×1 向量，表示每个点的雅可比行列式值
    
    % 确定插值点个数 N（原始点数为 N^2，去除(1,1)后为 N^2 - 1）
    % 确定插值点个数 N（原始点数为 N^2，去除(1,1)后为 N^2 - 1）
    n_points_filtered = size(filtered_points, 1);
    N = round((sqrt(4*n_points_filtered + 1) + 1)/2); % 解 N^2 - 1 = n_points_filtered
    
    % 启用符号运算工具箱
    syms xi eta
    % 获取插值点坐标（包括(1,1)）
    xi_nodes = unique([filtered_points(:,1); 1]);
    eta_nodes = unique([filtered_points(:,2); 1]);
    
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
    
    % 构建原始的二维拉格朗日基函数 phi_ij = h_i(xi) * h_j(eta)
    phi = sym(zeros(N, N));
    for i = 1:N
        for j = 1:N
            phi(i,j) = Lxi(i) * Leta(j);
        end
    end
    
    % 构建修正后的形函数 omega_ij
    omega = sym(zeros(N, N)); % 临时存储所有形函数，稍后调整索引
    % A组：1 <= i,j <= N-1
    for i = 1:N-1
        for j = 1:N-1
            omega(i,j) = phi(i,j);
        end
    end
    % B组：1 <= i <= N-1, j = N
    for i = 1:N-1
        omega(i,N) = phi(i,N) + gamma_i(i) * phi(N,N);
    end
    % C组：1 <= j <= N-1, i = N
    for j = 1:N-1
        omega(N,j) = phi(N,j) + gamma_i(j) * phi(N,N);
    end
    
    % 计算修正后形函数的偏导数
    domega_dxi = diff(omega, xi);
    domega_deta = diff(omega, eta);
    
    % 张量积构造二维偏导数矩阵(张量积构造的形函数是xi优先)
    J_m = sym(zeros(N*N, 2));
    for i = 1:N    % xi 方向索引
        for j = 1:N % eta 方向索引
            idx = (j-1)*N + i; % 按 eta 变化最快顺序（列优先）
            J_m(idx, 1) = domega_dxi(i,j); % dN/dxi
            J_m(idx, 2) = domega_deta(i,j); % dN/deta
        end
    end
    % 删除奇点对应的列
    J_m(end, :) = [];
    % 初始化输出
    J_p = zeros(n_points_filtered, 1);
    % 转换为句柄函数
    dN_handle = matlabFunction(J_m, 'Vars', [xi, eta]);
    % 计算每个点的雅可比行列式
    for p = 1:n_points_filtered
        % 获取参考坐标
        xi_val = filtered_points(p, 1);
        eta_val = filtered_points(p, 2);
        % 计算形状函数偏导数数值
        dN_numeric = dN_handle(xi_val, eta_val);
        J_p(p) = det(dN_numeric'*mapped_points);
    end
end
