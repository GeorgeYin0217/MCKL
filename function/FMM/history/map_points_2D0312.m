function mapped_struct_tree = map_points_2D0312(mapped_struct_tree, use_parallel)
    % use_parallel: 整数，0表示不启用并行计算，1表示启用并行计算
    if nargin < 2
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
    
    % 遍历每一层
    for lvl = 1:length(mapped_struct_tree)
        % 获取当前层的nodes
        current_nodes = mapped_struct_tree(lvl).nodes;
        n_boxes = length(current_nodes);
        
        % 预分配临时结果
        temp_nodes = current_nodes;
        
        % 根据use_parallel标志选择并行或串行处理
        if use_parallel == 1
            % 并行处理当前层的所有盒子
            parfor box_idx = 1:n_boxes
                % 获取当前盒子的边界和点集
                boundary = current_nodes(box_idx).boundary;
                points = current_nodes(box_idx).points;
                
                % 提取边界值
                x_min = boundary(1);
                x_max = boundary(2);
                y_min = boundary(3);
                y_max = boundary(4);
                
                % 初始化映射后的点集
                map_points = zeros(size(points));
                
                % 对x坐标和y坐标进行映射
                map_points(:,1) = -1 + 2*(points(:,1) - x_min)/(x_max - x_min);
                map_points(:,2) = -1 + 2*(points(:,2) - y_min)/(y_max - y_min);
                
                % 将结果存入临时结构
                temp_nodes(box_idx).map_points = map_points;
            end
        else
            % 串行处理当前层的所有盒子
            for box_idx = 1:n_boxes
                boundary = current_nodes(box_idx).boundary;
                points = current_nodes(box_idx).points;
                
                x_min = boundary(1);
                x_max = boundary(2);
                y_min = boundary(3);
                y_max = boundary(4);
                
                map_points = zeros(size(points));
                map_points(:,1) = -1 + 2*(points(:,1) - x_min)/(x_max - x_min);
                map_points(:,2) = -1 + 2*(points(:,2) - y_min)/(y_max - y_min);
                
                temp_nodes(box_idx).map_points = map_points;
            end
        end
        
        % 更新当前层的nodes
        mapped_struct_tree(lvl).nodes = temp_nodes;
    end
end