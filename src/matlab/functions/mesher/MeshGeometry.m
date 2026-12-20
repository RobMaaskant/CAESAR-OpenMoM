function [Mesh, Geom, varargout] = MeshGeometry(Mesh, Geom, Const)
% MeshGeometry  Generate a triangular mesh from numbered planar polygons.

    Polygons = Geom.Polygons;
    if isempty(Polygons) || size(Polygons, 2) ~= 4 || any(~isfinite(Polygons(:)))
        error('Supply finite polygon rows [x y z polygonNumber].');
    end
    IDs = unique(Polygons(:, 4));
    if ~isequal(IDs(:), (1:numel(IDs)).') || any(diff(Polygons(:, 4)) < 0)
        error('Group polygon numbers in ascending order starting at 1.');
    end
    ResBoundaryNodes = Geom.ResolutionBoundaryNodes;
    CellSize         = Mesh.CellSize;

    RotationMatrices = ComputeRotationMatrices(Polygons);

    BoundaryNodes3D   = GenerateAllPolygonBoundaryNodes(Polygons, ResBoundaryNodes);
    InternalNodes3D   = GenerateAllPolygonInternalNodes(Polygons, CellSize, RotationMatrices);
    ConnectionNodes3D = GenerateAllPolygonConnectionNodes(Polygons, BoundaryNodes3D, RotationMatrices);
    ConnectionNodes3D = RemoveCoincidingNodesPerPolygon(ConnectionNodes3D);

    EdgeConstraints = GenerateEdgeConstraintList(BoundaryNodes3D);
    % Keep boundary nodes first so edge constraints retain their indices.
    PolygonNodes3D = [BoundaryNodes3D; InternalNodes3D];
    PolygonNodes3D = RemoveCoincidingNodesPerPolygon(PolygonNodes3D);

    [Tri, PolygonNodes3D, TriFromPolygonNo] = Mesh3DPolygons(PolygonNodes3D, RotationMatrices, EdgeConstraints);
    [Tri, TriFromPolygonNo, Nodes] = AddNodesToMesh(Tri, TriFromPolygonNo, PolygonNodes3D(:, 1:3), ConnectionNodes3D);

    Nodes = IterativeMeshEqualization(Tri, Nodes, BoundaryNodes3D, 3);

    Geom.Nodes = Nodes;

    Mesh.TriFromPolygonNo = TriFromPolygonNo;

    Mesh.r1               = Nodes(Tri(:, 1), :);
    Mesh.r2               = Nodes(Tri(:, 2), :);
    Mesh.r3               = Nodes(Tri(:, 3), :);
    Mesh.rc               = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    [Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);

    Mesh.tri = Tri;

    if nargout == 3
        varargout = {BoundaryNodes3D};
    end
end
