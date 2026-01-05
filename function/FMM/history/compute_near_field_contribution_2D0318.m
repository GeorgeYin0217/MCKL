function w_total = compute_near_field_contribution_2D0318(tree_6, q_1, use_parallel)
    % 计算FMM近场贡献
    % 输入：
    %   tree_6 - 包含nodes字段的struct数组（已预计算precomputed_A_matrix）
    %   q_1 - 权重向量，按indices索引对应
    %   use_parallel - 并行计算开关，0表示不启用，1表示启用
    % 输出：
    %   w_total - 所有盒子计算得到的近场贡献向量，按indices顺序排列
    
    %% 步骤1：获取最底层数据
    num_layers = length(tree_6);
    bottom_layer = tree_6(num_layers).nodes;
    num_boxes = length(bottom_layer); % 注意：应为bottom_layer
    
    %% 步骤2：初始化输出向量
    total_points = length(q_1);
    w_total = zeros(total_points, 1, 'double');
    
    %% 步骤3：计算近场贡献
    if use_parallel == 1 && ~isempty(gcp('nocreate'))
        % 预切分q_1并存储到临时结构
        q_sliced = cell(num_boxes, 1);
        indices_sliced = cell(num_boxes, 1);
        for box_idx = 1:num_boxes
            box = bottom_layer(box_idx);
            q_sliced{box_idx} = q_1(box.h_unaccept); % 提前提取q子向量
            indices_sliced{box_idx} = box.indices;   % 存储对应索引
        end
        
        % 并行计算
        w_temp = cell(num_boxes, 1);
        parfor box_idx = 1:num_boxes
            box = bottom_layer(box_idx);
            q_local = q_sliced{box_idx}; % 使用切片后的q
            w = box.precomputed_A_matrix * q_local;
            w_temp{box_idx} = struct('w', w, 'indices', indices_sliced{box_idx});
        end
        
        % 合并结果
        for box_idx = 1:num_boxes
            w_data = w_temp{box_idx};
            w_total(w_data.indices) = w_data.w;
        end
    else
        % 串行计算
        for box_idx = 1:num_boxes
            box = bottom_layer(box_idx);
            w_total(box.indices) = box.precomputed_A_matrix * q_1(box.h_unaccept);
        end
    end
end