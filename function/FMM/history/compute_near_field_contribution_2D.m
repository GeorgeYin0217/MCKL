function w_total = compute_near_field_contribution_2D(tree_6, A_handle, unique_coords, q_1, use_parallel)
    % 计算FMM近场贡献
    % 输入：
    %   tree_6 - 包含nodes字段的struct数组
    %   A_handle - 核函数句柄 A(x, y)，输入二维坐标x和y，返回标量
    %   unique_coords - 二维坐标点集，用于h_unaccept索引指向的点
    %   q_1 - 权重向量，按indices索引对应
    %   use_parallel - 并行计算开关，0表示不启用，1表示启用
    % 输出：
    %   w_total - 所有盒子计算得到的近场贡献向量，按indices顺序排列
    
    %% 步骤1：获取最底层数据
    num_layers = length(tree_6); % tree_6的总层数
    bottom_layer = tree_6(num_layers).nodes; % 最底层的nodes字段
    num_boxes = length(bottom_layer); % 底层盒子数量
    
    %% 步骤2：初始化输出向量
    total_points = length(q_1); % q_1的长度即总点数
    w_total = zeros(total_points, 1); % 初始化全局输出向量
    
    %% 步骤3：遍历每个盒子并计算近场贡献
    if use_parallel == 1 && ~isempty(gcp('nocreate')) % 检查是否启用并行且有并行池
        w_temp = cell(num_boxes, 1); % 临时存储每个盒子的w及其indices
        
        parfor box_idx = 1:num_boxes
            % 提取当前盒子数据
            box = bottom_layer(box_idx);
            points = box.points;            % 盒子内的函数点坐标 (n_points x 2)
            indices = box.indices;          % 盒子内的函数点索引
            h_unaccept = box.h_unaccept;    % 不可接受点索引
            
            n_points = size(points, 1);     % 当前盒子的点数
            n_unaccept = length(h_unaccept);% 不可接受点的数量
            
            % 构建核矩阵 A
            A_matrix = zeros(n_points, n_unaccept); % 初始化A矩阵
            for i = 1:n_points
                x = points(i, :); % 当前盒子的第i个点坐标
                for j = 1:n_unaccept
                    y = unique_coords(h_unaccept(j), :); % h_unaccept指向的点坐标
                    A_matrix(i, j) = A_handle(x, y); % 计算核函数值
                end
            end
            
            % 获取权重 q
            q = q_1(h_unaccept); % 根据h_unaccept索引提取权重
            
            % 计算近场贡献 w = A * q
            w = A_matrix * q;
            
            % 存储结果及其索引
            w_temp{box_idx} = struct('w', w, 'indices', indices);
        end
        
        %% 步骤4：合并并行结果
        for box_idx = 1:num_boxes
            w_data = w_temp{box_idx};
            w_total(w_data.indices) = w_data.w; % 按indices放入全局向量
        end
    else
        for box_idx = 1:num_boxes
            % 提取当前盒子数据
            box = bottom_layer(box_idx);
            points = box.points;            % 盒子内的函数点坐标 (n_points x 2)
            indices = box.indices;          % 盒子内的函数点索引
            h_unaccept = box.h_unaccept;    % 不可接受点索引
            
            n_points = size(points, 1);     % 当前盒子的点数
            n_unaccept = length(h_unaccept);% 不可接受点的数量
            
            % 构建核矩阵 A
            A_matrix = zeros(n_points, n_unaccept); % 初始化A矩阵
            for i = 1:n_points
                x = points(i, :); % 当前盒子的第i个点坐标
                for j = 1:n_unaccept
                    y = unique_coords(h_unaccept(j), :); % h_unaccept指向的点坐标
                    A_matrix(i, j) = A_handle(x, y); % 计算核函数值
                end
            end
            
            % 获取权重 q
            q = q_1(h_unaccept); % 根据h_unaccept索引提取权重
            
            % 计算近场贡献 w = A * q
            w = A_matrix * q;
            
            % 按indices放入全局向量
            w_total(indices) = w;
        end
    end
end