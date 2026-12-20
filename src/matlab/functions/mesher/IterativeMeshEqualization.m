function Nodes = IterativeMeshEqualization(Tri, Nodes, BoundaryNodes3D, NumberOfIterations)
% IterativeMeshEqualization  Smooth interior nodes while preserving boundaries and folds.

    for NoOfIter = 1:NumberOfIterations
        for n = 1:size(Nodes, 1)
            [a, ~]                = find(Tri == n);
            NodesUnderTest        = Tri(a, :);
            NeighbouringNodes     = unique(NodesUnderTest(NodesUnderTest ~= n)); % Find neighbouring nodes
            NoOfNeighbouringNodes = size(NeighbouringNodes, 1);
            DiffVec = [Nodes(n, 1) - BoundaryNodes3D(:, 1) ...
                     Nodes(n, 2) - BoundaryNodes3D(:, 2) ...
                     Nodes(n, 3) - BoundaryNodes3D(:, 3)];
            Diff = DiffVec(:, 1).^2 + DiffVec(:, 2).^2 + DiffVec(:, 3).^2;
            if sum(Diff < 1e-20, 1) == 0 % Node under test not a boundary node?
                Normals = [];
                if NoOfNeighbouringNodes > 2
                    for m = 2:NoOfNeighbouringNodes
                        NormalToPlane = [0 0 0];
                        Count         = 1;
                        while ~any(NormalToPlane) && Count <= NoOfNeighbouringNodes
                            NormalToPlane = VectorProduct(Nodes(NeighbouringNodes(Count), :) - Nodes(n, :), ...
                                                        Nodes(NeighbouringNodes(m), :) - Nodes(n, :));
                            Count = Count + 1;
                        end
                        if ~any(NormalToPlane)
                            break
                        end
                        NormalToPlane = NormalToPlane ./ norm(NormalToPlane, 2);
                        Normals       = [Normals; NormalToPlane];
                    end
                    % Move a node only if all neighbouring faces are coplanar.
                    if size(Normals, 1) == NoOfNeighbouringNodes - 1 && ...
                            all(abs(Normals * Normals(1, :).') > 1 - 1e-12)
                        Nodes(n, 1:3) = sum(Nodes(NeighbouringNodes, 1:3), 1) ./ NoOfNeighbouringNodes;
                    end
                end
            end
        end
    end
end
