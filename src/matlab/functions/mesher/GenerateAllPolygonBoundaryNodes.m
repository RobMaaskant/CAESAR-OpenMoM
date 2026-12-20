function BoundaryNodes3D = GenerateAllPolygonBoundaryNodes(Polygons, ResBoundaryNodes)
% GenerateAllPolygonBoundaryNodes  Sample polygon boundaries and append the polygon numbers.

    BoundaryNodes3D = [];
    NoOfPolygons    = Polygons(end, end);
    for n = 1:NoOfPolygons
        PolygonIndex    = Polygons(:, 4) == n;
        PolygonVertices = Polygons(PolygonIndex, 1:3);
        if ~isscalar(ResBoundaryNodes)
            BN = GenerateBoundaryNodes(PolygonVertices, ResBoundaryNodes(n));
        else
            BN = GenerateBoundaryNodes(PolygonVertices, ResBoundaryNodes);
        end
        BoundaryNodes3D = [BoundaryNodes3D; BN n * ones(size(BN, 1), 1)];
    end
end
