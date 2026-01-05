function plot_adjusted_elems_2D(coordinates, adjust_elem)
    % 输入：
    % coordinates: Num×2 矩阵，每行是一个节点的二维坐标 (x, y)
    % adjust_elem: 3×N 矩阵，每列是一个调整后的三角形单元（顶点索引）
    % 功能：绘制网格，最后两行表示的边为红色，其余边为蓝色

    N = size(adjust_elem, 2); % 三角形数量
    Num = size(coordinates, 1); % 节点数量

    % 验证输入
    max_index = max(adjust_elem(:));
    if max_index > Num
        error('Error: adjust_elem 包含的顶点索引 %d 超出了 coordinates 的节点数量 %d', max_index, Num);
    end

    figure; % 创建新图形窗口
    hold on;

    for k = 1:N
        tri = adjust_elem(:, k); % 当前三角形的顶点索引
        v1 = coordinates(tri(1), :); % 第一个顶点坐标 (x, y)
        v2 = coordinates(tri(2), :); % 第二个顶点坐标 (x, y)
        v3 = coordinates(tri(3), :); % 第三个顶点坐标 (x, y)

        % 绘制边 (2D)
        % 调整过的边 (v2-v3) 用红色
        plot([v2(1), v3(1)], [v2(2), v3(2)], 'r-', 'LineWidth', 2);
        % 其余边 (v1-v2 和 v1-v3) 用蓝色
        plot([v1(1), v2(1)], [v1(2), v2(2)], 'b-', 'LineWidth', 1.5);
        plot([v1(1), v3(1)], [v1(2), v3(2)], 'b-', 'LineWidth', 1.5);
    end

    % 设置图形属性
    xlabel('X'); ylabel('Y');
    title('Adjusted Triangular Mesh');
    grid on;
    axis equal; % 保持比例一致
    hold off;
end