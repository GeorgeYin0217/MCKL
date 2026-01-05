function level_admissibility = analyze_level_admissibility_2D(tree, eta)
    % 此为详细版
    % 输入：
    % tree: 四叉树结构，由quadtree_2D_decomposition生成
    % eta: 可接受性判断参数
    % 输出：
    % level_admissibility: 结构体数组，每一层包含一个字段：
    %   - level: 层数
    %   - nodes: 该层的所有节点结构体数组
    %   - admissibility_matrix: 该层的可接受性矩阵（0表示不可接受，1表示可接受）

    % Step 1: 收集所有节点并按层分组
    all_nodes = collect_nodes_by_level(tree);
    max_level = max([all_nodes.level]);

    % Step 2: 为每一层生成可接受性矩阵
    level_admissibility = struct('level', {}, 'nodes', {}, 'admissibility_matrix', {});
    
    for lvl = 0:max_level
        % 提取当前层的节点
        level_nodes = all_nodes([all_nodes.level] == lvl);
        if isempty(level_nodes)
            continue;
        end
        
        % 获取节点数量
        num_nodes = length(level_nodes);
        
        % 初始化可接受性矩阵
        admissibility_matrix = zeros(num_nodes, num_nodes);
        
        % 按节点编号排序，确保矩阵顺序与编号一致
        [~, sort_idx] = sort([level_nodes.level_number], 2, 'ascend');
        level_nodes = level_nodes(sort_idx);
        
        % 计算每一对节点的可接受性
        for i = 1:num_nodes
            for j = 1:num_nodes
                if i == j
                    % 对角元素不可接受（通常为稠密矩阵块）
                    admissibility_matrix(i, j) = 0;
                else
                    % 调用check_admissibility判断可接受性
                    admissibility_matrix(i, j) = check_admissibility_2D(level_nodes(i), level_nodes(j), eta);
                end
            end
        end
        
        % 保存当前层的结果
        level_admissibility(end+1) = struct(...
            'level', lvl, ...
            'nodes', level_nodes, ...
            'admissibility_matrix', admissibility_matrix);
    end
end

% 辅助函数：递归收集所有节点并按层分组
function nodes = collect_nodes_by_level(tree)
    % 输出：
    % nodes: 结构体数组，包含所有节点的level_number、parent_level_number、boundary等信息
    
    nodes = struct('level', {}, 'level_number', {}, 'parent_level_number', {}, ...
                   'boundary', {}, 'points', {}, 'indices', {});
    
    % 调用递归函数
    nodes = traverse_tree(tree, nodes);
    
    function nodes = traverse_tree(node, nodes)
        if isempty(node)
            return;
        end
        
        % 添加当前节点，包括parent_level_number
        nodes(end+1) = struct(...
            'level', node.level_number(1), ...
            'level_number', node.level_number(2), ...
            'parent_level_number', node.parent_level_number, ...
            'boundary', node.boundary, ...
            'points', node.points, ...
            'indices', node.indices);
        
        % 递归遍历子节点
        if ~isempty(node.children)
            for i = 1:length(node.children)
                nodes = traverse_tree(node.children{i}, nodes);
            end
        end
    end
end