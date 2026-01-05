function w_total = compute_near_field_contribution_2D0316_1(tree_6, q_1, use_parallel)
    % 计算FMM近场贡献
    % 输入：
    %   tree_6 - 包含nodes字段的struct数组（已预计算precomputed_A_matrix）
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
            indices = box.indices;          % 盒子内的函数点索引
            h_unaccept = box.h_unaccept;    % 不可接受点索引
            
            % 使用预计算的核矩阵 A
            A_matrix = box.precomputed_A_matrix; % 直接从预计算字段获取
            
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
            indices = box.indices;          % 盒子内的函数点索引
            h_unaccept = box.h_unaccept;    % 不可接受点索引
            
            % 使用预计算的核矩阵 A
            A_matrix = box.precomputed_A_matrix; % 直接从预计算字段获取
            
            % 获取权重 q
            q = q_1(h_unaccept); % 根据h_unaccept索引提取权重
            
            % 计算近场贡献 w = A * q
            w = A_matrix * q;
            
            % 按indices放入全局向量
            w_total(indices) = w;
        end
    end
end