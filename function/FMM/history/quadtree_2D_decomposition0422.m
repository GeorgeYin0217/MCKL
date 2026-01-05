function tree = quadtree_2D_decomposition0422(unique_coords, unicoord_indics, max_points, min_points, method)
    % 输入：
    % unique_coords: 2D点集，[N×2]矩阵，每行是一个点的x,y坐标
    % unicoord_indics: 点集的索引集合，[N×1]向量，与unique_coords对应
    % max_points: 每个节点最大点数，控制划分深度
    % min_points: 每个网格最小点数，避免空网格
    % method: 划分方法，1为方法1（最小点数+空区域检查），2为方法2（动态中位数）
    % 输出：
    % tree: 四叉树结构，包含点坐标、索引、层级编号(level, number)、父盒索引(parent_level, parent_number)和叶子标记(leaf_box)

    % 检查输入一致性
    if size(unique_coords, 1) ~= length(unicoord_indics)
        error('unique_coords和unicoord_indics的长度必须相同');
    end
    if ~ismember(method, [1, 2])
        error('method必须为1或2');
    end
    
    % 获取初始边界
    x_min = min(unique_coords(:,1));
    x_max = max(unique_coords(:,1));
    y_min = min(unique_coords(:,2));
    y_max = max(unique_coords(:,2));
    
    % 创建初始节点，包含坐标和索引，初始层级编号为(0,0)，无父节点设为[-1, -1]，初始leaf_box设为0
    root = struct('points', unique_coords, ...
                  'indices', unicoord_indics, ...
                  'boundary', [x_min, x_max, y_min, y_max], ...
                  'children', [], ...
                  'level_number', [1, 1], ... % 根节点为(1,1)
                  'parent_level_number', [0, 0], ... % 根节点无父节点
                  'leaf_box', 0); % 初始设为非叶子节点
                 
    % 递归构建四叉树并编号
    tree = build_quadtree(root, max_points, method);
    
    % 嵌套函数：递归构建四叉树并赋值层级编号、父盒索引和叶子标记
    function node = build_quadtree(node, max_points, method)
        % 如果点数少于阈值，停止划分，标记为叶子节点
        if size(node.points, 1) <= max_points
            node.leaf_box = 1; % 点数少于max_points，无法再分，是叶子节点
            return;
        end
        
        % 根据方法选择划分策略
        if method == 1
            % 方法1：最小点数阈值 + 空区域检查
            if size(node.points, 1) <= min_points
                node.leaf_box = 1; % 点数少于min_points，无法再分，是叶子节点
                return;
            end
            
            % 计算几何中点
            x_mid = (node.boundary(1) + node.boundary(2)) / 2;
            y_mid = (node.boundary(3) + node.boundary(4)) / 2;
        else % method == 2
            % 方法2：动态中位数划分
            x = node.points(:,1);
            y = node.points(:,2);
            x_mid = median(x); % x坐标中位数
            y_mid = median(y); % y坐标中位数
        end
        
        % 将点分为四个子区域
        x = node.points(:,1);
        y = node.points(:,2);
        
        % 四个象限的点集
        idx1 = x <= x_mid & y <= y_mid; % 左下
        idx2 = x > x_mid & y <= y_mid;  % 右下
        idx3 = x > x_mid & y > y_mid;   % 右上
        idx4 = x <= x_mid & y > y_mid;  % 左上
        
        % 检查是否所有子区域都有点，若没有则停止划分，标记为叶子节点
        if ~any(idx1) || ~any(idx2) || ~any(idx3) || ~any(idx4)
            node.leaf_box = 1; % 无法有效划分，是叶子节点
            return;
        end
        
        % 创建子节点数组
        node.children = cell(4,1);
        
        % 获取当前节点的层数和编号
        current_level = node.level_number(1);
        current_number = node.level_number(2);
        
        % 子区域1：左下
        if any(idx1)
            if current_level == 0
                child_num = 1;
            else
                child_num = (current_number - 1) * 4 + 1;
            end
            child1 = struct('points', node.points(idx1,:), ...
                           'indices', node.indices(idx1), ...
                           'boundary', [node.boundary(1), x_mid, node.boundary(3), y_mid], ...
                           'children', [], ...
                           'level_number', [current_level + 1, child_num], ...
                           'parent_level_number', [current_level, current_number], ...
                           'leaf_box', 0); % 初始设为非叶子节点
            node.children{1} = build_quadtree(child1, max_points, method);
        end
        
        % 子区域2：右下
        if any(idx2)
            if current_level == 0
                child_num = 2;
            else
                child_num = (current_number - 1) * 4 + 2;
            end
            child2 = struct('points', node.points(idx2,:), ...
                           'indices', node.indices(idx2), ...
                           'boundary', [x_mid, node.boundary(2), node.boundary(3), y_mid], ...
                           'children', [], ...
                           'level_number', [current_level + 1, child_num], ...
                           'parent_level_number', [current_level, current_number], ...
                           'leaf_box', 0); % 初始设为非叶子节点
            node.children{2} = build_quadtree(child2, max_points, method);
        end
        
        % 子区域3：右上
        if any(idx3)
            if current_level == 0
                child_num = 3;
            else
                child_num = (current_number - 1) * 4 + 3;
            end
            child3 = struct('points', node.points(idx3,:), ...
                           'indices', node.indices(idx3), ...
                           'boundary', [x_mid, node.boundary(2), y_mid, node.boundary(4)], ...
                           'children', [], ...
                           'level_number', [current_level + 1, child_num], ...
                           'parent_level_number', [current_level, current_number], ...
                           'leaf_box', 0); % 初始设为非叶子节点
            node.children{3} = build_quadtree(child3, max_points, method);
        end
        
        % 子区域4：左上
        if any(idx4)
            if current_level == 0
                child_num = 4;
            else
                child_num = (current_number - 1) * 4 + 4;
            end
            child4 = struct('points', node.points(idx4,:), ...
                           'indices', node.indices(idx4), ...
                           'boundary', [node.boundary(1), x_mid, y_mid, node.boundary(4)], ...
                           'children', [], ...
                           'level_number', [current_level + 1, child_num], ...
                           'parent_level_number', [current_level, current_number], ...
                           'leaf_box', 0); % 初始设为非叶子节点
            node.children{4} = build_quadtree(child4, max_points, method);
        end
        
        % 如果有子节点，则当前节点不是叶子节点，保持leaf_box为0
        % 如果没有子节点（理论上不会发生，因为前面已检查），leaf_box已设为1
    end
end