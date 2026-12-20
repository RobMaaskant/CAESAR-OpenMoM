function EdgeConstraints = GenerateEdgeConstraintList(PolygonNodes)
% GenerateEdgeConstraintList  List consecutive boundary nodes and the closing edge of each polygon.

    EdgeConstraints = zeros(size(PolygonNodes, 1), 3);

    if ~isempty(PolygonNodes)
        NodesCount = 0;
        for n = 1:PolygonNodes(end, end)
            N                         = nnz(PolygonNodes(:, 4) == n);
            NodesIndex1               = 1:N;
            NodesIndex2               = NodesIndex1 + 1;
            NodesIndex2(end)          = 1;
            Index                     = NodesIndex1 + NodesCount;
            EdgeConstraints(Index, 1) = NodesIndex1;
            EdgeConstraints(Index, 2) = NodesIndex2;
            EdgeConstraints(Index, 3) = n;
            NodesCount                = NodesCount + N;
        end
    else
        EdgeConstraints = [];
    end

end
