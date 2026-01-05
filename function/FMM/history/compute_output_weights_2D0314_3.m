function mapped_struct_tree = compute_output_weights_2D0314_3(mapped_struct_tree, q_1, p_end, use_parallel)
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
        
        % 计算当前层每个盒子的m_out
        if lvl == n_levels
            % 最底层：使用q_1和indices计算输出向量
            if use_parallel == 1
                m_out_temp = cell(n_boxes, 1); % 临时存储m_out
                parfor box_idx = 1:n_boxes
                    M2M = current_nodes(box_idx).M2M;
                    indices = current_nodes(box_idx).indices;
                    input_vector = q_1(indices);
                    m_out_temp{box_idx} = M2M * input_vector; % 存储到临时变量
                end
                % 将结果转移到temp_nodes
                for box_idx = 1:n_boxes
                    temp_nodes(box_idx).m_out = m_out_temp{box_idx};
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
                m_out_temp = cell(n_boxes, 1); % 临时存储m_out
                parfor box_idx = 1:n_boxes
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
                    m_out_temp{box_idx} = M2M * input_vector;
                end
                % 将结果转移到temp_nodes
                for box_idx = 1:n_boxes
                    temp_nodes(box_idx).m_out = m_out_temp{box_idx};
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
        
        % 更新当前层的nodes（包含m_out）
        mapped_struct_tree(lvl).nodes = temp_nodes;
        
        % 计算当前层每个盒子的w_out
        if use_parallel == 1
            w_out_temp = cell(n_boxes, 1); % 临时存储w_out
            parfor box_idx = 1:n_boxes
                A_sub = temp_nodes(box_idx).A_sub;
                neighbor_indices = temp_nodes(box_idx).local_new_admissible_neighbors;
                
                m1 = [];
                for neighbor_idx = neighbor_indices
                    if neighbor_idx >= 1 && neighbor_idx <= n_boxes
                        m1 = [m1; temp_nodes(neighbor_idx).m_out];
                    end
                end
                
                if ~isempty(A_sub)
                    w_out_temp{box_idx} = A_sub * m1;
                else
                    w_out_temp{box_idx} = zeros(size(temp_nodes(box_idx).m_out));
                end
            end
            % 将结果转移到temp_nodes
            for box_idx = 1:n_boxes
                temp_nodes(box_idx).w_out = w_out_temp{box_idx};
            end
        else
            for box_idx = 1:n_boxes
                A_sub = temp_nodes(box_idx).A_sub;
                neighbor_indices = temp_nodes(box_idx).local_new_admissible_neighbors;
                
                m1 = [];
                for neighbor_idx = neighbor_indices
                    if neighbor_idx >= 1 && neighbor_idx <= n_boxes
                        m1 = [m1; temp_nodes(neighbor_idx).m_out];
                    end
                end
                
                if ~isempty(A_sub)
                    w_out = A_sub * m1;
                else
                    w_out = zeros(size(temp_nodes(box_idx).m_out));
                end
                temp_nodes(box_idx).w_out = w_out;
            end
        end
        
        % 更新当前层的nodes（包含m_out和w_out）
        mapped_struct_tree(lvl).nodes = temp_nodes;
    end
end