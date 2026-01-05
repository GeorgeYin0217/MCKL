function level_admissibility = analyze_level_admissibility_2D0315(tree, eta, use_parallel)

    % 功能：分析四叉树每层的可接受性，并在 nodes 中新增两个字段存储邻居索引
    % 输入：
    %   tree: 四叉树结构，根节点层级为 1，包含 leaf_box 字段
    %   eta: 可接受性判断参数
    %   use_parallel: 并行计算标识，0 = 不启用，1 = 启用
    % 输出：
    %   level_admissibility: 结构体数组，每层包含：
    %     - level: 层数（从 1 开始）
    %     - nodes: 该层节点数组，新增字段：
    %       - local_new_admissible_neighbors: 局部索引（1,2,3...）
    %       - global_new_admissible_neighbors: 全局索引（level_number(2)，如 1,3,7）
    %       - leaf_box: 节点对应的权重（与 indices 对应）
    %       - h_unaccept: 该盒子的不可接受点索引
    %     - admissibility_matrix: 可接受性矩阵（0=不可接受，1=可接受）

    % 输入参数校验
    if nargin < 3
        use_parallel = 0; % 默认不启用并行计算
    end
    if ~ismember(use_parallel, [0, 1])
        error('use_parallel must be 0 or 1');
    end

    % Step 1: 按层收集所有节点，并获取全局点索引总数
    all_nodes = collect_nodes_by_level(tree);
    max_level = max([all_nodes.level]);
    all_indices = unique(vertcat(all_nodes.indices)); % 全局所有点的索引

    % Step 2: 初始化输出结构体
    level_admissibility = struct('level', {}, 'nodes', {}, 'admissibility_matrix', {});

    % Step 3: 逐层处理，从 1 开始
    for lvl = 1:max_level
        % 获取当前层节点并按 level_number(2) 排序
        level_nodes = all_nodes([all_nodes.level] == lvl);
        if isempty(level_nodes)
            continue;
        end
        [~, sort_idx] = sort([level_nodes.level_number], 'ascend');
        level_nodes = level_nodes(sort_idx);
        num_nodes = length(level_nodes);

        % 获取当前层所有 level_number(2)
        current_level_nums = [level_nodes.level_number];

        % 初始化可接受性矩阵和临时结果存储
        admissibility_matrix = zeros(num_nodes, num_nodes);
        local_new_neighbors_all = cell(num_nodes, 1);
        global_new_neighbors_all = cell(num_nodes, 1);
        h_unaccept_all = cell(num_nodes, 1); % 新增：存储不可接受点索引

        if lvl == 1
            % 层级 1：根节点层，无父节点，不可接受点为全部点
            if use_parallel
                parfor i = 1:num_nodes
                    [admiss_row, local_new, global_new] = compute_admissibility_lvl1(...
                        i, level_nodes, current_level_nums, eta, num_nodes);
                    admissibility_matrix(i, :) = admiss_row;
                    local_new_neighbors_all{i} = local_new;
                    global_new_neighbors_all{i} = global_new;
                    % 新增：根节点层不可接受点为全部点
                    h_unaccept_all{i} = all_indices;
                end
            else
                for i = 1:num_nodes
                    [admiss_row, local_new, global_new] = compute_admissibility_lvl1(...
                        i, level_nodes, current_level_nums, eta, num_nodes);
                    admissibility_matrix(i, :) = admiss_row;
                    local_new_neighbors_all{i} = local_new;
                    global_new_neighbors_all{i} = global_new;
                    h_unaccept_all{i} = all_indices;
                end
            end
        else
            % 层级 > 1：利用父节点信息
            prev_level_admiss = level_admissibility(lvl - 1);
            prev_admiss_matrix = prev_level_admiss.admissibility_matrix;
            prev_nodes = prev_level_admiss.nodes;
            prev_level_nums = [prev_nodes.level_number];

            % 获取父节点索引
            parent_level_numbers = vertcat(level_nodes.parent_level_number);
            parent_level = parent_level_numbers(:, 1);
            parent_level_num = parent_level_numbers(:, 2);
            parent_indices = zeros(num_nodes, 1);
            for i = 1:num_nodes
                if parent_level(i) == 0
                    parent_indices(i) = 0;
                else
                    idx = find(prev_level_nums == parent_level_num(i), 1);
                    if isempty(idx)
                        error('Level %d, node %d: parent_level_number [%d, %d] not found in level %d', ...
                              lvl, i, parent_level(i), parent_level_num(i), lvl-1);
                    end
                    parent_indices(i) = idx;
                end
            end

            % 计算可接受性矩阵并记录新增邻居和不可接受点索引
            if use_parallel
                parfor i = 1:num_nodes
                    [admiss_row, local_new, global_new, h_unaccept] = compute_admissibility_and_h(...
                        i, level_nodes, current_level_nums, eta, num_nodes, ...
                        parent_indices, prev_admiss_matrix, prev_nodes);
                    admissibility_matrix(i, :) = admiss_row;
                    local_new_neighbors_all{i} = local_new;
                    global_new_neighbors_all{i} = global_new;
                    h_unaccept_all{i} = h_unaccept;
                end
            else
                for i = 1:num_nodes
                    [admiss_row, local_new, global_new, h_unaccept] = compute_admissibility_and_h(...
                        i, level_nodes, current_level_nums, eta, num_nodes, ...
                        parent_indices, prev_admiss_matrix, prev_nodes);
                    admissibility_matrix(i, :) = admiss_row;
                    local_new_neighbors_all{i} = local_new;
                    global_new_neighbors_all{i} = global_new;
                    h_unaccept_all{i} = h_unaccept;
                end
            end
        end

        % 将临时结果赋值给 level_nodes
        for i = 1:num_nodes
            level_nodes(i).local_new_admissible_neighbors = local_new_neighbors_all{i};
            level_nodes(i).global_new_admissible_neighbors = global_new_neighbors_all{i};
            level_nodes(i).h_unaccept = h_unaccept_all{i}; % 新增：赋值 h_unaccept
        end

        % 保存当前层结果
        level_admissibility(end+1) = struct(...
            'level', lvl, ...
            'nodes', level_nodes, ...
            'admissibility_matrix', admissibility_matrix);
    end
end

% 辅助函数：计算第 1 层的可接受性（保持不变）
function [admiss_row, local_new_neighbors, global_new_neighbors] = compute_admissibility_lvl1(...
    i, level_nodes, current_level_nums, eta, num_nodes)
    admiss_row = zeros(1, num_nodes);
    local_new_neighbors = [];
    global_new_neighbors = [];
    for j = 1:num_nodes
        if i == j
            admiss_row(j) = 0;
        else
            is_admissible = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
            admiss_row(j) = is_admissible;
            if is_admissible
                local_new_neighbors(end+1) = j;
                global_new_neighbors(end+1) = current_level_nums(j);
            end
        end
    end
end

% 辅助函数：计算第 N 层（N > 1）的可接受性和不可接受点索引
function [admiss_row, local_new_neighbors, global_new_neighbors, h_unaccept] = compute_admissibility_and_h(...
    i, level_nodes, current_level_nums, eta, num_nodes, parent_indices, prev_admiss_matrix, prev_nodes)
    admiss_row = zeros(1, num_nodes);
    local_new_neighbors = [];
    global_new_neighbors = [];
    parent_i = parent_indices(i);
    
    % 从父节点继承不可接受点索引
    if parent_i == 0
        h_unaccept = level_nodes(i).indices; % 如果无父节点，初始化为自身所有点
    else
        h_unaccept = prev_nodes(parent_i).h_unaccept; % 继承父节点的 h_unaccept
    end

    % 计算可接受性和更新 h_unaccept
    for j = 1:num_nodes
        if i == j
            admiss_row(j) = 0;
        else
            parent_j = parent_indices(j);
            if parent_i == 0 || parent_j == 0
                is_admissible = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
            elseif prev_admiss_matrix(parent_i, parent_j) == 1
                is_admissible = 1;
            else
                is_admissible = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
            end
            admiss_row(j) = is_admissible;
            if is_admissible && (parent_i == 0 || prev_admiss_matrix(parent_i, parent_j) == 0)
                local_new_neighbors(end+1) = j;
                global_new_neighbors(end+1) = current_level_nums(j);
                % 新增：从 h_unaccept 中移除新增邻居盒子的 indices
                h_unaccept = setdiff(h_unaccept, level_nodes(j).indices);
            end
        end
    end
end

% 辅助函数：递归收集所有节点并按层分组（添加 h_unaccept 初始化）
function nodes = collect_nodes_by_level(tree)
    nodes = struct('level', {}, 'level_number', {}, 'parent_level_number', {}, ...
                   'boundary', {}, 'points', {}, 'indices', {}, 'leaf_box', {}, 'h_unaccept', {});
    nodes = traverse_tree(tree, nodes);

    function nodes = traverse_tree(node, nodes)
        if isempty(node)
            return;
        end
        if isfield(node, 'leaf_box')
            leaf_box = node.leaf_box;
        else
            leaf_box = [];
        end
        nodes(end+1) = struct(...
            'level', node.level_number(1), ...
            'level_number', node.level_number(2), ...
            'parent_level_number', node.parent_level_number, ...
            'boundary', node.boundary, ...
            'points', node.points, ...
            'indices', node.indices, ...
            'leaf_box', leaf_box, ...
            'h_unaccept', []); % 初始化 h_unaccept 为空
        if isfield(node, 'children') && ~isempty(node.children)
            for i = 1:length(node.children)
                nodes = traverse_tree(node.children{i}, nodes);
            end
        end
    end
end