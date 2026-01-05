function projected_points = map_to_triangle_elements_2D(filtered_points, filtered_weights, coordinates, elements, lambda,parallel_flag)
    % MAP_TO_PHYSICAL_ELEMENTS 将标准单元的点映射到物理单元
    % 输入:
    %   filtered_points - 标准单元上的点坐标 (n_points × 2)
    %   filtered_weights - 对应的权重 (n_points × 1)
    %   coordinates - 网格顶点的坐标 (n_nodes × 2)
    %   elements - 网格顶点单元连接信息 (4 × n_elements)
    %   parallel_flag - 并行计算标识 (0:串行, 1:并行)
    % 输出:
    %   projected_points - 包含每个单元投影坐标的cell数组 (1 × n_elements)

    % 获取维度信息
    n_points = size(filtered_points, 1);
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
            projected_points{i} = process_triangle_element_parallel_2D(i, elements, coordinates, filtered_points, filtered_weights,lambda);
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
        P1 = element_coords(1, :);
        P2 = element_coords(2, :);
        P4 = element_coords(3, :);
        
        % 计算P2P4的中点作为虚拟的P3
        P3_new = (P2 + P4) / 2;
        
        % 构造四边形坐标：P1, P2, P3_new, P4
        x = [P1(1); P2(1); P3_new(1); P4(1)];
        y = [P1(2); P2(2); P3_new(2); P4(2)];
        mapped_points = zeros(n_points, 2);
        
        for j = 1:n_points
            xi = filtered_points(j, 1);
            eta = filtered_points(j, 2);
            N = 0.25 * [(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
            mapped_points(j, :) = [N*x, N*y];
        end        
        J_p = get_2D_jacobian_triangle(filtered_points, mapped_points,lambda);
        result = [mapped_points(:, 1), mapped_points(:, 2), filtered_weights, J_p];
    end
end