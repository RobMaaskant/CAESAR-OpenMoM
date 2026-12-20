function PolygonNodes3D = RemoveCoincidingNodesPerPolygon(PolygonNodes3D)
% RemoveCoincidingNodesPerPolygon  Merge coincident nodes separately within each polygon.

    if ~isempty(PolygonNodes3D)
        NoOfPolygons      = max(PolygonNodes3D(:, 4));
        PolygonVertices3D = [];
        for n = 1:NoOfPolygons
            Nodes     = PolygonNodes3D(PolygonNodes3D(:, 4) == n, [1 2 3]);
            Count     = 1;
            NoOfNodes = size(Nodes, 1);
            while Count < NoOfNodes
                DiffVec = [Nodes(:, 1) - Nodes(Count, 1) ...
                         Nodes(:, 2) - Nodes(Count, 2) ...
                         Nodes(:, 3) - Nodes(Count, 3)];
                Diff      = DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + DiffVec(:, 3).^2;
                IndexTrue = find(Diff < 1e-20);
                if size(IndexTrue, 1) > 1
                    Nodes(IndexTrue(2:end), :) = [];
                end
                NoOfNodes = size(Nodes, 1);
                Count     = Count + 1;
            end
            PolygonVertices3D = [PolygonVertices3D; Nodes n * ones(NoOfNodes, 1)];
        end
        PolygonNodes3D = PolygonVertices3D;
    end
end
