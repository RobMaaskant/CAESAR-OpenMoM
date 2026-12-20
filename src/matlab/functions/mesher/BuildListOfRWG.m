function [RWG, JunctionRWGs] = BuildListOfRWG(Nodes, Tri)
% BuildListOfRWG  Find interior edges and separate RWGs at junctions.

    % Columns are the positive free node, edge node, negative free node,
    % second edge node, positive triangle and negative triangle.
    RWG               = zeros(0, 6);
    NumberOfRWG       = 0;
    NumberOfTriangles = size(Tri, 1);
    OriginalMatrix    = [1 2 3; 1 2 3; 1 2 3]';
    RotationMatrix    = [1 2 3; 2 3 1; 3 1 2]';

    for n = 1:NumberOfTriangles
        TriangleDiff = [Tri(n, 1) - Tri(n + 1:end, 1) Tri(n, 2) - Tri(n + 1:end, 2) ...
                        Tri(n, 3) - Tri(n + 1:end, 3) Tri(n, 1) - Tri(n + 1:end, 2) ...
                        Tri(n, 2) - Tri(n + 1:end, 3) Tri(n, 3) - Tri(n + 1:end, 1) ...
                        Tri(n, 1) - Tri(n + 1:end, 3) Tri(n, 2) - Tri(n + 1:end, 1) ...
                        Tri(n, 3) - Tri(n + 1:end, 2)];
        ZeroLocations = (TriangleDiff == 0);
        NumberOfZeros = sum(ZeroLocations, 2);
        NeighbouringTriangle = find(NumberOfZeros == 2) + n;
        NumberOfNeighbouringTriangles = size(NeighbouringTriangle, 1);
        for m = 1:NumberOfNeighbouringTriangles
            NumberOfRWG         = NumberOfRWG + 1;
            Row                 = ZeroLocations(NeighbouringTriangle(m) - n, :);
            Pos                 = find(Row' == 1);
            Index1              = OriginalMatrix(Pos(1));
            Index2              = OriginalMatrix(Pos(2));
            Index3              = RotationMatrix(Pos(1));
            Index4              = RotationMatrix(Pos(2));
            CommonEdgePoint1    = Tri(NeighbouringTriangle(m), Index3);
            CommonEdgePoint2    = Tri(NeighbouringTriangle(m), Index4);
            CornerVertex1       = Tri(n, 6 - Index1 - Index2);
            CornerVertex2       = Tri(NeighbouringTriangle(m), 6 - Index3 - Index4);
            RWG(NumberOfRWG, :) = [CornerVertex1 CommonEdgePoint1 CornerVertex2 CommonEdgePoint2 n NeighbouringTriangle(m)];
        end
    end

    % Identify junctions by both edge nodes. Different edges may share a midpoint.
    if isempty(RWG)
        JunctionRWGs = zeros(0, 6);
        return
    end
    EdgePairs         = sort(RWG(:, [2 4]), 2);
    [Edges, ~, Group] = unique(EdgePairs, 'rows');
    Multiplicity      = accumarray(Group, 1, [size(Edges, 1) 1]);
    EdgeNodes         = Edges(Multiplicity > 1, :);
    RWGsToBeRemoved   = Multiplicity(Group) > 1;
    EdgeCenters       = (Nodes(EdgeNodes(:, 1), :) + Nodes(EdgeNodes(:, 2), :)) / 2;
    rc                = (Nodes(Tri(:, 1), :) + Nodes(Tri(:, 2), :) + Nodes(Tri(:, 3), :)) / 3;

    RWGsToBeAdded = zeros(0, 6);
    for n = 1:size(EdgeCenters, 1)
        TriIndex = find(sum(ismember(Tri, EdgeNodes(n, 1)) + ismember(Tri, EdgeNodes(n, 2)), 2) == 2); % Triangles connected to this edge
        TriVecs  = [(rc(TriIndex, 1) - EdgeCenters(n, 1)) (rc(TriIndex, 2) - EdgeCenters(n, 2)) (rc(TriIndex, 3) - EdgeCenters(n, 3))];
        NormVecs = sqrt(TriVecs(:, 1).^2 + TriVecs(:, 2).^2 + TriVecs(:, 3).^2);
        TriVecs  = [TriVecs(:, 1) ./ NormVecs TriVecs(:, 2) ./ NormVecs TriVecs(:, 3) ./ NormVecs];

        RefVec     = TriVecs(1, :);
        Angles     = acos(max(-1, min(1, TriVecs * RefVec.')));
        [~, Index] = sort(Angles); % Find angles from smallest to larger between first triangle and other triangles [0, pi]
        Tplus      = TriIndex(1);
        Tminus     = TriIndex(Index(2));
        RefVec     = TriVecs(Index(2), :);

        for m = 2:size(TriVecs, 1)
            Angles     = acos(max(-1, min(1, TriVecs * RefVec.')));
            [~, Index] = sort(Angles);
            Tplus      = [Tplus; Tminus(m - 1)];
            Tminus     = [Tminus; TriIndex(Index(2))];
            RefVec     = TriVecs(Index(2), :);
            if Tminus(m) == Tplus(m - 1)
                Tminus(m) = TriIndex(Index(3));
                RefVec    = TriVecs(Index(3), :);
            end
        end
        for m = 1:size(Tplus, 1)
            FreeNodeTplus  = Tri(Tplus(m), ~ismember(Tri(Tplus(m), :), EdgeNodes(n, :)));
            FreeNodeTminus = Tri(Tminus(m), ~ismember(Tri(Tminus(m), :), EdgeNodes(n, :)));
            CommonNodes    = Tri(Tplus(m),  ismember(Tri(Tplus(m), :), EdgeNodes(n, :)));
            RWGsToBeAdded  = [RWGsToBeAdded; FreeNodeTplus CommonNodes(1) FreeNodeTminus CommonNodes(2) Tplus(m) Tminus(m)];
        end
    end

    RWG(RWGsToBeRemoved, :) = [];
    JunctionRWGs            = RWGsToBeAdded;
end
