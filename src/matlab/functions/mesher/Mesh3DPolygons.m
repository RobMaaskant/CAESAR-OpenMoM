function [Tri, PolygonNodes3D, TriFromPolygonNo] = ...
    Mesh3DPolygons(PolygonNodes3D, RotationMatrices, EdgeConstraints)
% Mesh3DPolygons  Triangulate in each local plane and merge coincident nodes.

    NoOfPolygons     = max(PolygonNodes3D(:, 4));
    Tri              = [];
    TriFromPolygonNo = [];
    for n = 1:NoOfPolygons
        RotationMatrix      = RotationMatrices(:, :, n);
        PolygonIndex        = PolygonNodes3D(:, 4) == n;
        PolygonVertices3D   = PolygonNodes3D(PolygonIndex, 1:3);
        r1                  = PolygonVertices3D(1, :);
        NoOfPolygonVertices = size(PolygonVertices3D, 1);
        Vertices2D          = (RotationMatrix * (PolygonVertices3D - repmat(r1, NoOfPolygonVertices, 1)).').';
        Constraints         = EdgeConstraints(EdgeConstraints(:, 3) == n, [1 2]);
        tri                 = Mesh2DPolygon(Vertices2D(:, 1), Vertices2D(:, 2), Constraints);
        NodeIndices         = find(PolygonIndex);
        Tri                 = [Tri; reshape(NodeIndices(tri), size(tri))];
        TriFromPolygonNo    = [TriFromPolygonNo; repmat(n, size(tri, 1), 1)];
    end

    [PolygonNodes3D, Tri, ~, ~] = TriRWGRenumberingForTouchingMeshes(PolygonNodes3D, Tri);
end
