function plot_2D_Mesh(coordinates, elements)
    % 功能：绘制二维三角形或四边形网格并标记节点编号
    % 输入：
    %   coordinates - 节点坐标数组 (Nx2，列为x和y)
    %   elements - 元素连接数组 (3xM或4xM，列为每个元素的节点索引)
    % 输出：网格的可视化图

    % 提取x和y坐标
    x = coordinates(:, 1);  % 第一列：x坐标
    y = coordinates(:, 2);  % 第二列：y坐标
    num_nodes = length(x);  % 节点总数
    num_elements = size(elements, 2);  % 元素总数
    nodes_per_element = size(elements, 1);  % 每个元素的节点数（3或4）

    % 根据节点数判断元素类型
    if nodes_per_element == 3
        element_type = 'triangle';
        num_points = 4;  % 三角形：3个节点 + 1个闭合点
    elseif nodes_per_element == 4
        element_type = 'quadrilateral';
        num_points = 5;  % 四边形：4个节点 + 1个闭合点
    else
        error('不支持的元素类型：每个元素必须有3或4个节点');
    end

    % 创建图形窗口
    figure('Position', [100, 100, 600, 500]);
    hold on;

    % 预分配x_elem和y_elem数组
    x_elem = zeros(num_points, 1);  % 预分配x坐标数组
    y_elem = zeros(num_points, 1);  % 预分配y坐标数组

    % 循环绘制每个元素
    for i = 1:num_elements
        % 获取当前元素的节点索引
        node_idx = elements(:, i);
        % 提取这些节点的x, y坐标
        x_elem(1:nodes_per_element) = x(node_idx);  % 填充节点坐标
        y_elem(1:nodes_per_element) = y(node_idx);
        % 闭合元素，重复第一个节点
        x_elem(nodes_per_element + 1) = x_elem(1);
        y_elem(nodes_per_element + 1) = y_elem(1);
        % 绘制元素
        plot(x_elem, y_elem, 'b-', 'LineWidth', 1.5);
    end

    % 绘制并标记节点
    plot(x, y, 'ro', 'MarkerSize', 6, 'LineWidth', 1.5); % 红色圆圈表示节点
    for i = 1:num_nodes
        text(x(i), y(i), sprintf('%d', i), ...
             'FontSize', 10, 'Color', 'black', ...
             'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', ...
             'FontWeight', 'bold');
    end

    % 自定义图形设置
    grid on;  % 显示网格
    axis equal;  % 确保纵横比正确
    if strcmp(element_type, 'triangle')
        title('三角形网格可视化与节点编号');  % 三角形标题
    else
        title('四边形网格可视化与节点编号');  % 四边形标题
    end
    xlabel('x');  % x轴标签
    ylabel('y');  % y轴标签
    hold off;  % 结束绘图保持状态
end