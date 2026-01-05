function projected_points = map_to_physical_elements_2D(points, weights, coordinates, elements, parallel_flag)
    % MAP_TO_PHYSICAL_ELEMENTS 将标准单元的点映射到物理单元
    % 输入:
    %   points - 标准单元上的点坐标 (n_points × 2)
    %   weights - 对应的权重 (n_points × 1)
    %   coordinates - 网格顶点的坐标 (n_nodes × 2)
    %   elements - 网格顶点单元连接信息 (4 × n_elements)
    %   parallel_flag - 并行计算标识 (0:串行, 1:并行)
    % 输出:
    %   projected_points - 包含每个单元投影坐标的cell数组 (1 × n_elements)

    % 获取维度信息
    n_points = size(points, 1);
    n_elements = size(elements, 2);

    % 初始化输出cell数组
    projected_points = cell(1, n_elements);
    for i = 1:n_elements
        projected_points{i} = zeros(n_points, 4);
    end

    % 根据并行标志选择计算方式
    if parallel_flag == 1
        if isempty(gcp('nocreate'))
            parpool; % 启动默认并行池
        end
        parfor i = 1:n_elements
            % 并行模式下仍需传递完整数据，但只广播一次
            projected_points{i} = process_element_parallel_2D(i, elements, coordinates, points, weights, n_points);
        end
    else
        % 串行模式：预提取数据，只传递必要的子集
        for i = 1:n_elements
            element_nodes = elements(:, i);
            element_coords = coordinates(element_nodes, :);
            projected_points{i} = process_serial(element_coords);
        end
    end

    % 串行模式下的局部函数，只处理当前单元数据
    function result = process_serial(element_coords)
        x = element_coords(:, 1);
        y = element_coords(:, 2);
        mapped_points = zeros(n_points, 2);
        
        for j = 1:n_points
            xi = points(j, 1);
            eta = points(j, 2);
            N = 0.25 * [(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
            mapped_points(j, :) = [N*x, N*y];
        end        
        J_p = get_2D_jacobian(points, mapped_points);
        result = [mapped_points(:, 1), mapped_points(:, 2), weights, J_p];
    end
end