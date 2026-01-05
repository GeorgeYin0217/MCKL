function result = process_triangle_element_parallel_2D(i, elements, coordinates, filtered_points, weights,lambda)
    % PROCESS_ELEMENT 处理单个单元的映射计算（并行模式）
    % 输入:
    %   i - 当前单元索引
    %   elements - 单元连接信息 (3 × n_elements) 假设为三角形P1P2P4
    %   coordinates - 所有节点的物理坐标 (n_nodes × 2)
    %   filtered_points - 标准单元上的点坐标 (n_points × 2)
    %   weights - 对应的权重 (n_points × 1)
    %   n_points - 点的数量
    % 输出:
    %   result - 当前单元的投影坐标和相关信息 (n_points_filtered × 4)

    element_nodes = elements(:, i);  % 三角形的3个节点
    element_coordinates = coordinates(element_nodes, :);
    n_points_filtered = length(filtered_points);
    % 三角形的顶点：P1, P2, P4
    P1 = element_coordinates(1, :);
    P2 = element_coordinates(2, :);
    P4 = element_coordinates(3, :);
    
    % 计算P2P4的中点作为虚拟的P3
    P3_new = (P2 + P4) / 2;
    
    % 构造四边形坐标：P1, P2, P3_new, P4
    x = [P1(1); P2(1); P3_new(1); P4(1)];
    y = [P1(2); P2(2); P3_new(2); P4(2)];
    
    
    mapped_points = zeros(n_points_filtered, 2);
    
    % 对过滤后的点进行映射
    for j = 1:n_points_filtered
        xi = filtered_points(j, 1);
        eta =filtered_points(j, 2);
        N = 0.25 * [(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
        mapped_points(j, :) = [N*x, N*y];
    end
    
    J_p = get_2D_jacobian_triangle(filtered_points, mapped_points,lambda);
    result = [mapped_points(:, 1), mapped_points(:, 2), weights, J_p];
end