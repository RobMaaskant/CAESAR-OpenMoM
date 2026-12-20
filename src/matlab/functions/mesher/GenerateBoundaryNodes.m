function BoundaryNodes = GenerateBoundaryNodes(Vertices, ResBoundaryNodes)
% GenerateBoundaryNodes  Sample the closed boundary without repeating the first vertex.

    validateattributes(ResBoundaryNodes, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    DiffVectors   = circshift(Vertices, -1) - Vertices;
    DiffVecLength = sqrt(DiffVectors(:, 1).^2 + DiffVectors(:, 2).^2 + DiffVectors(:, 3).^2);
    if any(DiffVecLength == 0)
        error('Consecutive polygon vertices must be distinct.');
    end
    DiffUnitVec   = [DiffVectors(:, 1) ./ DiffVecLength DiffVectors(:, 2) ./ DiffVecLength DiffVectors(:, 3) ./ DiffVecLength];
    StepSizeVec   = DiffUnitVec * ResBoundaryNodes;
    NoOfVertices  = size(Vertices, 1);
    BoundaryNodes = [];
    for n = 1:NoOfVertices
        BN    = Vertices(n, :);
        Count = 0;
        while norm(DiffUnitVec(n, :) * ResBoundaryNodes * (Count + 1), 2) < (norm(DiffVectors(n, :), 2) - 0.5 * ResBoundaryNodes)
            Count = Count + 1;
            BN    = [BN; BN(1, :) + DiffUnitVec(n, :) * ResBoundaryNodes * Count];
        end
        BoundaryNodes = [BoundaryNodes; BN];
    end
end
