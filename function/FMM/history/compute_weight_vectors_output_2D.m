function tree_7 = compute_weight_vectors_output_2D(tree_6L, q_1, p)
    % 输入：
    % tree_6L: 已包含M2M_layer字段的结构数组（原始树）
    % q_1: 初始权重向量（底层输入）
    % p: 递归停止的层级（1 <= p <= n_levels）
    %
    % 输出：
    % tree_7: 新树，复制tree_6L的所有字段，并新增：
    %   - weight_vector_output: 每层计算得到的权重向量
    %
    % 计算逻辑：
    % - 从底层（n_levels）开始，q_2 = M2M_layer(n_levels) * q_1
    % - 递归向上，例如 q_3 = M2M_layer(n_levels-1) * q_2
    % - 直到层级p停止，存储每层的权重向量到weight_vector_output字段
    
    % 获取总层数
    n_levels = length(tree_6L);
    
    % 验证输入
    if p < 1 || p > n_levels
        error('p must be between 1 and %d (total levels)', n_levels);
    end
    
    % 创建新树，复制tree_6L的所有数据
    tree_7 = tree_6L;
    
    % 初始化当前权重向量
    current_q = q_1;
    
    % 从底层向上递归计算
    for lvl = n_levels:-1:p
        % 提取当前层的M2M_layer
        M = tree_7(lvl).M2M_layer;
        
        % 检查M2M_layer是否为空
        if isempty(M)
            error('M2M_layer is empty at level %d', lvl);
        end
        
        % 检查维度匹配
        if size(M, 2) ~= length(current_q)
            error('M2M_layer column size (%d) does not match q length (%d) at level %d', ...
                size(M, 2), length(current_q), lvl);
        end
        
        % 计算新的权重向量
        current_q = M * current_q;
        
        % 存储到新树的对应层的weight_vector_output字段
        tree_7(lvl).weight_vector_output = current_q;
    end
end