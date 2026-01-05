function mapped_struct_tree = compute_output_weights_2D0314_1(mapped_struct_tree, q_1, p_end, use_parallel)
    % mapped_struct_tree: 输入的结构数组
    % q_1: 初始输入列向量
    % p_end: 目标层级（从上到下的标号），只计算到这一层
    % use_parallel: 0表示串行，1表示并行
    if nargin < 4
        use_parallel = 0; % 默认不使用并行计算
    end
    
    % 验证use_parallel参数
    if ~ismember(use_parallel, [0, 1])
        error('use_parallel must be 0 (serial) or 1 (parallel)');
    end
    
    % 获取总层数
    n_levels = length(mapped_struct_tree);
    
    % 验证p的有效性
    if p_end < 1 || p_end > n_levels
        error('p_end must be between 1 and %d (total levels)', n_levels);
    end
    
    % 如果启用并行计算且并行池未启动，则启动并行池
    if use_parallel == 1 && isempty(gcp('nocreate'))
        parpool;
    end
    
    % 从最底层向上计算到层级p_end
    for lvl = n_levels:-1:p_end
        current_nodes = mapped_struct_tree(lvl).nodes;
        n_boxes = length(current_nodes);
        temp_nodes = current_nodes;
        
        if lvl == n_levels
            % 最底层：使用q_1和indics计算输出向量
            if use_parallel == 1
                parfor box_idx = 1:n_boxes
                    M2M = current_nodes(box_idx).M2M; % 获取M2M矩阵
                    indices = current_nodes(box_idx).indices; % 获取索引
                    input_vector = q_1(indices); % 从q_1中提取对应权重
                    m_out = M2M * input_vector; % 矩阵乘法
                    temp_nodes(box_idx).m_out = m_out; % 存储输出向量
                end
            else
                for box_idx = 1:n_boxes
                    M2M = current_nodes(box_idx).M2M;
                    indices = current_nodes(box_idx).indices;
                    input_vector = q_1(indices);
                    m_out = M2M * input_vector;
                    temp_nodes(box_idx).m_out = m_out;
                end
            end
        else
            % 非最底层：基于子盒子的m_out或q_1计算
            next_level_nodes = mapped_struct_tree(lvl + 1).nodes;
            
            if use_parallel == 1
                parfor box_idx = 1:n_boxes
                    M2M = current_nodes(box_idx).M2M;
                    current_level = current_nodes(box_idx).level;
                    current_level_number = current_nodes(box_idx).level_number;
                    current_index = [current_level, current_level_number];
                    
                    % 查找子盒子的输出向量
                    child_m_out = [];
                    for child_idx = 1:length(next_level_nodes)
                        parent_info = next_level_nodes(child_idx).parent_level_number;
                        if isequal(parent_info, current_index)
                            child_m_out = [child_m_out; next_level_nodes(child_idx).m_out];
                        end
                    end
                    
                    % 计算输入向量和输出向量
                    if ~isempty(child_m_out)
                        % 使用子盒子的m_out作为输入
                        input_vector = child_m_out;
                    else
                        % 如果没有子盒子，使用q_1和indics
                        indices = current_nodes(box_idx).indices;
                        input_vector = q_1(indices);
                    end
                    m_out = M2M * input_vector;
                    temp_nodes(box_idx).m_out = m_out;
                end
            else
                for box_idx = 1:n_boxes
                    M2M = current_nodes(box_idx).M2M;
                    current_level = current_nodes(box_idx).level;
                    current_level_number = current_nodes(box_idx).level_number;
                    current_index = [current_level, current_level_number];
                    
                    child_m_out = [];
                    for child_idx = 1:length(next_level_nodes)
                        parent_info = next_level_nodes(child_idx).parent_level_number;
                        if isequal(parent_info, current_index)
                            child_m_out = [child_m_out; next_level_nodes(child_idx).m_out];
                        end
                    end
                    
                    if ~isempty(child_m_out)
                        input_vector = child_m_out;
                    else
                        indices = current_nodes(box_idx).indices;
                        input_vector = q_1(indices);
                    end
                    m_out = M2M * input_vector;
                    temp_nodes(box_idx).m_out = m_out;
                end
            end
        end
        
        % 更新当前层的nodes
        mapped_struct_tree(lvl).nodes = temp_nodes;
        
        % 计算当前层的total_m_out，将所有节点的m_out拼接
        total_m_out = [];
        for box_idx = 1:n_boxes
            total_m_out = [total_m_out; temp_nodes(box_idx).m_out];
        end
        mapped_struct_tree(lvl).total_m_out = total_m_out;
        
        % 添加计算total_w_out的功能
        if isfield(mapped_struct_tree(lvl), 'A_layer')
            A_layer = mapped_struct_tree(lvl).A_layer; % 获取当前层的A_layer矩阵
            total_w_out = A_layer * total_m_out; % 计算total_w_out
            mapped_struct_tree(lvl).total_w_out = total_w_out; % 存储结果
        else
            warning('A_layer field not found for level %d. Skipping total_w_out computation.', lvl);
            mapped_struct_tree(lvl).total_w_out = []; % 如果没有A_layer，设为空
        end
    end
end