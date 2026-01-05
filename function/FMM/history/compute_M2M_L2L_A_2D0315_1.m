function mapped_struct_tree = compute_M2M_L2L_A_2D0315_1(S, cheb_nodes, A_func, mapped_struct_tree, use_parallel)
    % 输入：
    % S: 句柄函数，接受两个二维坐标向量(a,b)，返回标量，用于M2M
    % cheb_nodes: N×2的标准区间[-1,1]×[-1,1]上的切比雪夫节点坐标
    % A_func: 句柄函数，接受两个二维坐标向量(x,y)，返回标量，用于系数矩阵A
    % mapped_struct_tree: 已包含map_points和map_cheb字段的结构数组
    % use_parallel: 0表示串行，1表示并行计算
    % 输出:
    % M2M_leaf:叶子盒M2M矩阵
    % M2M_nonleaf:非叶子盒M2M矩阵
    % A_layer:系数矩阵,叶子盒在前,非叶子盒在后,在A_layer矩阵中,叶子盒含有的cheb点排在前面(包括行和列)
    
    if nargin < 5
        use_parallel = 0; % 默认不使用并行计算
    end
    
    % 验证use_parallel参数
    if ~ismember(use_parallel, [0, 1])
        error('use_parallel must be 0 (serial) or 1 (parallel)');
    end
    
    % 如果启用并行计算且并行池未启动，则启动并行池
    if use_parallel == 1 && isempty(gcp('nocreate'))
        parpool;
    end
    
    % 获取总层数
    n_levels = length(mapped_struct_tree);
    
    % 遍历每一层
    for lvl = 1:n_levels
        current_nodes = mapped_struct_tree(lvl).nodes;
        n_boxes = length(current_nodes);
        
        % 计算每层的map_cheb总数
        n_cheb_per_box = size(current_nodes(1).map_cheb, 1); % 每盒子map_cheb点数
        total_cheb_points = n_boxes * n_cheb_per_box;
        
        % 计算切比雪夫节点数
        n_cheb = size(cheb_nodes, 1);
        
        % 识别叶子和非叶子盒子的索引
        leaf_indices = find([current_nodes.leaf_box] == 1); % 叶子盒子索引
        nonleaf_indices = find([current_nodes.leaf_box] == 0); % 非叶子盒子索引
        n_leaf_boxes = length(leaf_indices);
        n_nonleaf_boxes = length(nonleaf_indices);
        
        % 计算每盒子map_points数量
        map_points_counts = arrayfun(@(node) size(node.map_points, 1), current_nodes);
        map_points_leaf = sum(map_points_counts(leaf_indices));
        map_points_nonleaf = sum(map_points_counts(nonleaf_indices));
        
        % 初始化矩阵
        M2M_leaf = sparse(n_cheb * n_leaf_boxes, map_points_leaf); % 叶子盒子M2M矩阵
        M2M_nonleaf = sparse(n_cheb * n_nonleaf_boxes, map_points_nonleaf); % 非叶子盒子M2M矩阵
        A_layer = sparse(total_cheb_points, total_cheb_points); % A矩阵，叶子优先
        temp_nodes = current_nodes; % 用于存储每个盒子的结果
        
        % 根据use_parallel选择并行或串行处理
        if use_parallel == 1
            % 创建临时数组存储并行结果
            temp_results = cell(1, n_boxes);
            
            % 并行计算每个盒子
            parfor box_idx = 1:n_boxes
                temp_struct = struct();
                
                % 计算M2M和L2L
                map_points = current_nodes(box_idx).map_points;
                if ~isempty(map_points)
                    n_map = size(map_points, 1);
                    M2M = zeros(n_cheb, n_map);
                    for i = 1:n_cheb
                        for j = 1:n_map
                            M2M(i,j) = S(cheb_nodes(i,:), map_points(j,:));
                        end
                    end
                    temp_struct.M2M = M2M;
                    temp_struct.L2L = M2M'; % L2L为M2M的转置
                else
                    temp_struct.M2M = [];
                    temp_struct.L2L = [];
                end
                
                % 计算A的子块
                x = current_nodes(box_idx).map_cheb;
                admissible_neighbors = current_nodes(box_idx).local_new_admissible_neighbors;
                if ~isempty(admissible_neighbors)
                    n_neighbors = length(admissible_neighbors);
                    y = zeros(n_neighbors * n_cheb_per_box, 2);
                    y_indices = zeros(1, n_neighbors * n_cheb_per_box);
                    for k = 1:n_neighbors
                        neighbor_idx = admissible_neighbors(k);
                        start_idx = (k-1) * n_cheb_per_box + 1;
                        end_idx = k * n_cheb_per_box;
                        y(start_idx:end_idx, :) = current_nodes(neighbor_idx).map_cheb;
                        % 根据邻居盒子类型和索引计算偏移量
                        if current_nodes(neighbor_idx).leaf_box == 1
                            neighbor_offset = (find(leaf_indices == neighbor_idx) - 1) * n_cheb_per_box;
                        else
                            neighbor_offset = n_leaf_boxes * n_cheb_per_box + ...
                                (find(nonleaf_indices == neighbor_idx) - 1) * n_cheb_per_box;
                        end
                        y_indices(start_idx:end_idx) = neighbor_offset + 1 : neighbor_offset + n_cheb_per_box;
                    end
                    
                    A1 = zeros(n_cheb_per_box, n_neighbors * n_cheb_per_box);
                    for i = 1:n_cheb_per_box
                        for j = 1:(n_neighbors * n_cheb_per_box)
                            A1(i,j) = A_func(x(i,:), y(j,:));
                        end
                    end
                    
                    % 根据盒子类型和索引计算x偏移量
                    if current_nodes(box_idx).leaf_box == 1
                        x_offset = (find(leaf_indices == box_idx) - 1) * n_cheb_per_box;
                    else
                        x_offset = n_leaf_boxes * n_cheb_per_box + ...
                            (find(nonleaf_indices == box_idx) - 1) * n_cheb_per_box;
                    end
                    x_indices = x_offset + 1 : x_offset + n_cheb_per_box;
                    
                    temp_struct.A_sub = A1;
                    temp_struct.x_indices = x_indices;
                    temp_struct.y_indices = y_indices;
                else
                    temp_struct.A_sub = [];
                    temp_struct.x_indices = [];
                    temp_struct.y_indices = [];
                end
                
                temp_results{box_idx} = temp_struct;
            end
            
            % 并行计算后组装结果
            map_points_offset_leaf = 0;
            map_points_offset_nonleaf = 0;
            for box_idx = 1:n_boxes
                temp_struct = temp_results{box_idx};
                
                % 按索引顺序拼接M2M_leaf或M2M_nonleaf
                if current_nodes(box_idx).leaf_box == 1
                    leaf_pos = find(leaf_indices == box_idx); % 叶子盒子位置
                    if ~isempty(temp_struct.M2M)
                        n_map = size(temp_struct.M2M, 2);
                        row_start = (leaf_pos - 1) * n_cheb + 1;
                        row_end = leaf_pos * n_cheb;
                        col_start = map_points_offset_leaf + 1;
                        col_end = map_points_offset_leaf + n_map;
                        M2M_leaf(row_start:row_end, col_start:col_end) = temp_struct.M2M;
                        map_points_offset_leaf = col_end;
                    end
                else
                    nonleaf_pos = find(nonleaf_indices == box_idx); % 非叶子盒子位置
                    if ~isempty(temp_struct.M2M)
                        n_map = size(temp_struct.M2M, 2);
                        row_start = (nonleaf_pos - 1) * n_cheb + 1;
                        row_end = nonleaf_pos * n_cheb;
                        col_start = map_points_offset_nonleaf + 1;
                        col_end = map_points_offset_nonleaf + n_map;
                        M2M_nonleaf(row_start:row_end, col_start:col_end) = temp_struct.M2M;
                        map_points_offset_nonleaf = col_end;
                    end
                end
                
                % 存储单个盒子结果
                temp_nodes(box_idx).M2M = temp_struct.M2M;
                temp_nodes(box_idx).L2L = temp_struct.L2L;
                
                % 拼接A_layer
                if ~isempty(temp_struct.A_sub)
                    A_layer(temp_struct.x_indices, temp_struct.y_indices) = temp_struct.A_sub;
                    temp_nodes(box_idx).A_sub = temp_struct.A_sub;
                end
            end
        else
            % 串行计算
            map_points_offset_leaf = 0;
            map_points_offset_nonleaf = 0;
            for box_idx = 1:n_boxes
                % 计算M2M和L2L
                map_points = current_nodes(box_idx).map_points;
                if ~isempty(map_points)
                    n_map = size(map_points, 1);
                    M2M = zeros(n_cheb, n_map);
                    for i = 1:n_cheb
                        for j = 1:n_map
                            M2M(i,j) = S(cheb_nodes(i,:), map_points(j,:));
                        end
                    end
                    
                    % 按索引顺序拼接M2M_leaf或M2M_nonleaf
                    if current_nodes(box_idx).leaf_box == 1
                        leaf_pos = find(leaf_indices == box_idx);
                        row_start = (leaf_pos - 1) * n_cheb + 1;
                        row_end = leaf_pos * n_cheb;
                        col_start = map_points_offset_leaf + 1;
                        col_end = map_points_offset_leaf + n_map;
                        M2M_leaf(row_start:row_end, col_start:col_end) = M2M;
                        map_points_offset_leaf = col_end;
                    else
                        nonleaf_pos = find(nonleaf_indices == box_idx);
                        row_start = (nonleaf_pos - 1) * n_cheb + 1;
                        row_end = nonleaf_pos * n_cheb;
                        col_start = map_points_offset_nonleaf + 1;
                        col_end = map_points_offset_nonleaf + n_map;
                        M2M_nonleaf(row_start:row_end, col_start:col_end) = M2M;
                        map_points_offset_nonleaf = col_end;
                    end
                    
                    temp_nodes(box_idx).M2M = M2M;
                    temp_nodes(box_idx).L2L = M2M';
                end
                
                % 计算A的子块
                x = current_nodes(box_idx).map_cheb;
                admissible_neighbors = current_nodes(box_idx).local_new_admissible_neighbors;
                if ~isempty(admissible_neighbors)
                    n_neighbors = length(admissible_neighbors);
                    y = zeros(n_neighbors * n_cheb_per_box, 2);
                    y_indices = zeros(1, n_neighbors * n_cheb_per_box);
                    for k = 1:n_neighbors
                        neighbor_idx = admissible_neighbors(k);
                        start_idx = (k-1) * n_cheb_per_box + 1;
                        end_idx = k * n_cheb_per_box;
                        y(start_idx:end_idx, :) = current_nodes(neighbor_idx).map_cheb;
                        % 根据邻居盒子类型和索引计算偏移量
                        if current_nodes(neighbor_idx).leaf_box == 1
                            neighbor_offset = (find(leaf_indices == neighbor_idx) - 1) * n_cheb_per_box;
                        else
                            neighbor_offset = n_leaf_boxes * n_cheb_per_box + ...
                                (find(nonleaf_indices == neighbor_idx) - 1) * n_cheb_per_box;
                        end
                        y_indices(start_idx:end_idx) = neighbor_offset + 1 : neighbor_offset + n_cheb_per_box;
                    end
                    
                    A1 = zeros(n_cheb_per_box, n_neighbors * n_cheb_per_box);
                    for i = 1:n_cheb_per_box
                        for j = 1:(n_neighbors * n_cheb_per_box)
                            A1(i,j) = A_func(x(i,:), y(j,:));
                        end
                    end
                    
                    % 根据盒子类型和索引计算x偏移量
                    if current_nodes(box_idx).leaf_box == 1
                        x_offset = (find(leaf_indices == box_idx) - 1) * n_cheb_per_box;
                    else
                        x_offset = n_leaf_boxes * n_cheb_per_box + ...
                            (find(nonleaf_indices == box_idx) - 1) * n_cheb_per_box;
                    end
                    x_indices = x_offset + 1 : x_offset + n_cheb_per_box;
                    
                    A_layer(x_indices, y_indices) = A1;
                    temp_nodes(box_idx).A_sub = A1;
                end
            end
        end
        
        % 计算L2L_leaf和L2L_nonleaf
        L2L_leaf = M2M_leaf';
        L2L_nonleaf = M2M_nonleaf';
        
        % 更新当前层的数据
        mapped_struct_tree(lvl).nodes = temp_nodes;
        mapped_struct_tree(lvl).M2M_leaf = M2M_leaf;
        mapped_struct_tree(lvl).M2M_nonleaf = M2M_nonleaf;
        mapped_struct_tree(lvl).L2L_leaf = L2L_leaf;
        mapped_struct_tree(lvl).L2L_nonleaf = L2L_nonleaf;
        mapped_struct_tree(lvl).A_layer = A_layer;
    end
end