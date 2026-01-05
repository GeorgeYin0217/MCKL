function [singularEdge, adjust_elems] = adjust_elements_Tri_2D(elements)
% assignSingularEdges: 为给定的三角形网格分配“奇异边”，并返回新的连通性 adjust_elems
% 
% 输入:
%   elements: 3×N 的整数矩阵，每列是一张三角形单元的三个顶点编号
%
% 输出:
%   singularEdge: 1×N 的向量，singularEdge(t) = 1/2/3 表示第 t 个单元选哪条本地边为奇异边
%   adjust_elems: 3×N 的整数矩阵，为了保证奇异边对应的两个顶点都放在该列的最后两行，
%                 对每个单元顶点编号做了循环位移。
%
% 说明:
%   1) 每个三角形恰好有一条奇异边。
%   2) 如果一条边是奇异边，则与它相邻的两个三角形在该边上都标记为奇异边。
%   3) 返回的 adjust_elems 中，每列的最后两行 (row2, row3) 就是该三角形的奇异边顶点。

    N = size(elements, 2);          % 三角形单元数量
    singularEdge = zeros(1, N);     % 存储每个单元的奇异边，初始化为0表示未分配

    %% 1. 构建全局边 -> (单元,本地边) 的映射
    edgeMap = containers.Map('KeyType','char','ValueType','any');
    for t = 1:N
        v = elements(:, t);
        % 本地边: 
        % 1 -> (v1,v2)
        % 2 -> (v2,v3)
        % 3 -> (v3,v1)
        for eIdx = 1:3
            switch eIdx
                case 1
                    edge = sort(v([1,2]))';
                case 2
                    edge = sort(v([2,3]))';
                case 3
                    edge = sort(v([3,1]))';
            end
            key = sprintf('%d_%d', edge(1), edge(2));
            if ~isKey(edgeMap, key)
                edgeMap(key) = [t, eIdx];
            else
                edgeMap(key) = [edgeMap(key); t, eIdx];
            end
        end
    end

    %% 2. 为每个单元构建邻接信息
    neighbors = cell(1, N);
    for t = 1:N
        neighbors{t} = [];
    end
    allKeys = edgeMap.keys;
    for i = 1:length(allKeys)
        data = edgeMap(allKeys{i});
        % 若一条全局边由两个单元共享
        if size(data, 1) == 2
            t1  = data(1,1);   e1 = data(1,2);
            t2  = data(2,1);   e2 = data(2,2);
            neighbors{t1} = [neighbors{t1}, struct( ...
                                   'neighborTriangle',   t2, ...
                                   'sharedEdgeThis',     e1, ...
                                   'sharedEdgeNeighbor', e2 )];
            neighbors{t2} = [neighbors{t2}, struct( ...
                                   'neighborTriangle',   t1, ...
                                   'sharedEdgeThis',     e2, ...
                                   'sharedEdgeNeighbor', e1 )];
        end
    end

    %% 3. 回溯函数：依次为每个三角形指定奇异边
    function ok = assignEdgeToTriangle(t)
        if t > N
            % 全部单元都分配成功
            ok = true; 
            return;
        end
        if singularEdge(t) ~= 0
            % 如果该单元已经在传播过程中被分配了奇异边，则跳过
            ok = assignEdgeToTriangle(t + 1);
            return;
        end

        % 尝试在三角形 t 上分配本地边 1, 2, 3
        for candidateE = 1:3
            if canAssign(t, candidateE)
                % 分配 candidateE 给 t
                singularEdge(t) = candidateE;

                % 将共享此边的邻居做强制同步
                forcedNeighbors = neighborsSharingEdge(t, candidateE);
                oldValues = zeros(1, length(forcedNeighbors));
                consistent = true;

                for k = 1:length(forcedNeighbors)
                    nbTri  = forcedNeighbors(k).neighborTriangle;
                    nbEdge = forcedNeighbors(k).sharedEdgeNeighbor;
                    oldValues(k) = singularEdge(nbTri);

                    if oldValues(k) == 0
                        % 邻居尚未设置，则强制
                        singularEdge(nbTri) = nbEdge;
                        % 检查该邻居与它其他邻居是否冲突
                        if ~checkNeighborsConsistency(nbTri)
                            consistent = false;
                            break;
                        end
                    else
                        % 邻居已经有奇异边，若不符则冲突
                        if oldValues(k) ~= nbEdge
                            consistent = false;
                            break;
                        end
                    end
                end

                if consistent
                    ok = assignEdgeToTriangle(t + 1);
                    if ok
                        return;
                    end
                end

                % 回退
                for k = 1:length(forcedNeighbors)
                    singularEdge(forcedNeighbors(k).neighborTriangle) = oldValues(k);
                end
                singularEdge(t) = 0;
            end
        end

        % 所有候选都失败 -> 无解
        ok = false;
    end

    function tf = canAssign(tri, e)
        % 判断能否将 tri 的奇异边设置为 e，不与已分配的邻居冲突
        for nb = neighbors{tri}
            if nb.sharedEdgeThis == e
                nbTri  = nb.neighborTriangle;
                nbEdge = nb.sharedEdgeNeighbor;
                if singularEdge(nbTri) ~= 0 && singularEdge(nbTri) ~= nbEdge
                    tf = false;
                    return;
                end
            end
        end
        % 如果邻居已设置了与本单元共享边为奇异，则本单元必须匹配
        for nb = neighbors{tri}
            nbTri  = nb.neighborTriangle;
            nbEdge = nb.sharedEdgeNeighbor;
            if singularEdge(nbTri) == nbEdge
                if nb.sharedEdgeThis ~= e
                    tf = false;
                    return;
                end
            end
        end
        tf = true;
    end

    function forcedList = neighborsSharingEdge(tri, e)
        idx = arrayfun(@(x)(x.sharedEdgeThis == e), neighbors{tri});
        forcedList = neighbors{tri}(idx);
    end

    function tf = checkNeighborsConsistency(tri)
        e = singularEdge(tri);
        for nb = neighbors{tri}
            if nb.sharedEdgeThis == e
                nbTri  = nb.neighborTriangle;
                nbEdge = nb.sharedEdgeNeighbor;
                if singularEdge(nbTri) ~= 0 && singularEdge(nbTri) ~= nbEdge
                    tf = false;
                    return;
                end
            end
            if singularEdge(nb.neighborTriangle) == nb.sharedEdgeNeighbor ...
               && nb.sharedEdgeThis ~= e
                tf = false;
                return;
            end
        end
        tf = true;
    end

    % 开始回溯
    ok = assignEdgeToTriangle(1);

    if ~ok
        warning('No consistent singular-edge assignment found for this mesh.');
    end

    %% 4. 构造 adjust_elems: 把奇异边放到该列最后两行
    adjust_elems = zeros(3, N);
    for t = 1:N
        v = elements(:, t);
        e = singularEdge(t);
        % 按照 e 的不同，将列做循环位移
        % 目的: 使得最后两行 (row2, row3) 就是奇异边对应的两个顶点
        switch e
            case 1
                % e=1 => 原三角形 (v1,v2,v3), 奇异边是 (v1,v2)
                % 调整为 [v3; v1; v2]
                adjust_elems(:, t) = [v(3); v(1); v(2)];
            case 2
                % e=2 => (v2,v3)，保留为 [v1; v2; v3]
                adjust_elems(:, t) = [v(1); v(2); v(3)];
            case 3
                % e=3 => (v3,v1)，调整为 [v2; v3; v1]
                adjust_elems(:, t) = [v(2); v(3); v(1)];
            otherwise
                % 若没有找到可行分配，则 e=0
                adjust_elems(:, t) = v;
        end
    end
end