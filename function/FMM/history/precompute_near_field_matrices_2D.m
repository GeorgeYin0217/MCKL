function [A_matrix_total, h_unaccept_total, indices_total] = precompute_near_field_matrices_2D(tree_6)
    % 预计算FMM近场贡献所需的矩阵和索引向量
    % 输入：
    %   tree_6 - 包含nodes字段的struct数组（已预计算precomputed_A_matrix）
    % 输出：
    %   A_matrix_total - 拼接后的总核矩阵
    %   h_unaccept_total - 拼接后的不可接受点索引向量
    %   indices_total - 拼接后的函数点索引向量
    
    %% 步骤1：获取最底层数据
    num_layers = length(tree_6);           % tree_6的总层数
    bottom_layer = tree_6(num_layers).nodes; % 最底层的nodes字段
    num_boxes = length(bottom_layer);      % 底层盒子数量
    
    %% 步骤2：预估矩阵总大小并初始化存储
    total_rows = 0;
    total_cols = 0;
    for box_idx = 1:num_boxes
        box = bottom_layer(box_idx);
        [rows, ~] = size(box.precomputed_A_matrix);
        total_rows = total_rows + rows;
        total_cols = total_cols + length(box.h_unaccept);
    end
    
    % 初始化总矩阵和索引向量
    A_matrix_total = zeros(total_rows, total_cols);
    h_unaccept_total = zeros(total_cols, 1);
    indices_total = zeros(total_rows, 1);
    
    %% 步骤3：填充矩阵和索引向量
    row_offset = 0;
    col_offset = 0;
    for box_idx = 1:num_boxes
        box = bottom_layer(box_idx);
        
        % 当前盒子的矩阵和索引
        A_current = box.precomputed_A_matrix;
        h_unaccept_current = box.h_unaccept;
        indices_current = box.indices;
        
        % 获取当前块的大小
        [rows, ~] = size(A_current);
        cols = length(h_unaccept_current);
        
        % 填充A_matrix_total
        A_matrix_total(row_offset + 1:row_offset + rows, ...
                      col_offset + 1:col_offset + cols) = A_current;
        
        % 填充h_unaccept_total
        h_unaccept_total(col_offset + 1:col_offset + cols) = h_unaccept_current;
        
        % 填充indices_total
        indices_total(row_offset + 1:row_offset + rows) = indices_current;
        
        % 更新偏移量
        row_offset = row_offset + rows;
        col_offset = col_offset + cols;
    end
end