function level_admissibility = analyze_level_admissibility_2D0312_1(tree, eta)
    % 功能：分析四叉树每层的可接受性，并在 nodes 中新增两个字段存储邻居索引
    % 输入：
    %   tree: 四叉树结构，根节点层级为 1
    %   eta: 可接受性判断参数
    % 输出：
    %   level_admissibility: 结构体数组，每层包含：
    %     - level: 层数（从 1 开始）
    %     - nodes: 该层节点数组，新增字段：
    %       - local_new_admissible_neighbors: 局部索引（1,2,3...）
    %       - global_new_admissible_neighbors: 全局索引（level_number(2)，如 1,3,7）
    %     - admissibility_matrix: 可接受性矩阵（0=不可接受，1=可接受）

    % Step 1: 按层收集所有节点
    all_nodes = collect_nodes_by_level(tree);
    max_level = max([all_nodes.level]);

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

        % 初始化可接受性矩阵
        admissibility_matrix = zeros(num_nodes, num_nodes);

        if lvl == 1
            % 层级 1：根节点层，无父节点，直接计算可接受性
            for i = 1:num_nodes
                for j = 1:num_nodes
                    if i == j
                        admissibility_matrix(i, j) = 0;
                    else
                        admissibility_matrix(i, j) = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
                    end
                end
            end
            % 层级 1 的新增可接受邻居：存储局部和全局索引
            for i = 1:num_nodes
                pos_indices = find(admissibility_matrix(i, :) == 1);
                level_nodes(i).local_new_admissible_neighbors = pos_indices; % 局部索引
                level_nodes(i).global_new_admissible_neighbors = current_level_nums(pos_indices); % 全局索引
            end
        else
            % 层级 > 1：利用父节点信息
            prev_level_admiss = level_admissibility(lvl - 1); % 上一层
            prev_admiss_matrix = prev_level_admiss.admissibility_matrix;
            prev_nodes = prev_level_admiss.nodes;
            num_prev_nodes = length(prev_nodes);
            prev_level_nums = [prev_nodes.level_number]; % 上一层所有 level_number(2)

            % 获取当前层的父节点信息
            parent_level_numbers = vertcat(level_nodes.parent_level_number);
            parent_level = parent_level_numbers(:, 1); % 父节点层级
            parent_level_num = parent_level_numbers(:, 2); % 父节点 level_number(2)
            parent_indices = zeros(num_nodes, 1);

            % 映射父节点编号到上一层索引
            for i = 1:num_nodes
                if parent_level(i) == 0 % 根节点无父节点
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

            % 计算可接受性矩阵
            for i = 1:num_nodes
                for j = 1:num_nodes
                    if i == j
                        admissibility_matrix(i, j) = 0;
                    else
                        parent_i = parent_indices(i);
                        parent_j = parent_indices(j);
                        if parent_i == 0 || parent_j == 0 % 无父节点
                            admissibility_matrix(i, j) = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
                        elseif prev_admiss_matrix(parent_i, parent_j) == 1
                            admissibility_matrix(i, j) = 1; % 父节点可接受
                        else
                            admissibility_matrix(i, j) = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
                        end
                    end
                end
            end

            % 计算新增可接受邻居，存储局部和全局索引
            for i = 1:num_nodes
                parent_i = parent_indices(i);
                pos_indices = find(admissibility_matrix(i, :) == 1); % 位置索引
                parent_j_list = parent_indices(pos_indices);
                if parent_i == 0
                    level_nodes(i).local_new_admissible_neighbors = pos_indices; % 局部索引
                    level_nodes(i).global_new_admissible_neighbors = current_level_nums(pos_indices); % 全局索引
                else
                    is_new = prev_admiss_matrix(parent_i, parent_j_list) == 0;
                    level_nodes(i).local_new_admissible_neighbors = pos_indices(is_new); % 局部索引
                    level_nodes(i).global_new_admissible_neighbors = current_level_nums(pos_indices(is_new)); % 全局索引
                end
            end
        end

        % 保存当前层结果
        level_admissibility(end+1) = struct(...
            'level', lvl, ...
            'nodes', level_nodes, ...
            'admissibility_matrix', admissibility_matrix);
    end
end

% 辅助函数：递归收集所有节点并按层分组
function nodes = collect_nodes_by_level(tree)
    nodes = struct('level', {}, 'level_number', {}, 'parent_level_number', {}, ...
                   'boundary', {}, 'points', {}, 'indices', {});
    nodes = traverse_tree(tree, nodes);
    
    function nodes = traverse_tree(node, nodes)
        if isempty(node)
            return;
        end
        nodes(end+1) = struct(...
            'level', node.level_number(1), ...
            'level_number', node.level_number(2), ...
            'parent_level_number', node.parent_level_number, ...
            'boundary', node.boundary, ...
            'points', node.points, ...
            'indices', node.indices);
        if isfield(node, 'children') && ~isempty(node.children)
            for i = 1:length(node.children)
                nodes = traverse_tree(node.children{i}, nodes);
            end
        end
    end
end