function [Mesh, Geom] = CombineDisjointMeshes(MeshA, GeomA, MeshB, GeomB)
% CombineDisjointMeshes  Append a second mesh and shift its node, triangle and port indices.

    % 25-Aug-2025 Rob Maaskant, Chalmers

    if isempty(MeshA) || isempty(GeomA)
        Mesh = MeshB;
        Geom = GeomB;
    else
        Mesh = MeshA;
        Geom = GeomA;

        NoOfNodes = size(Geom.Nodes, 1);
        NoOfTri   = size(Mesh.tri, 1);
        if isempty(Geom.Polygons)
            NoOfPolygons = 0;
        else
            NoOfPolygons = max(Geom.Polygons(:, 4));
        end
        NoOfRWGs = size(Mesh.RWG, 1);

        Geom.Nodes = [Geom.Nodes; GeomB.Nodes];
        if ~isempty(GeomB.Polygons)
            Geom.Polygons = [Geom.Polygons; [GeomB.Polygons(:, [1 2 3]) GeomB.Polygons(:, 4) + NoOfPolygons]];
        end
        Geom.ResolutionBoundaryNodes = [Geom.ResolutionBoundaryNodes; GeomB.ResolutionBoundaryNodes];
        Geom.Ports.VoltageGap.Pos = [Geom.Ports.VoltageGap.Pos; GeomB.Ports.VoltageGap.Pos];
        Mesh.Ports.VoltageGap.RWGPortIndex = [Mesh.Ports.VoltageGap.RWGPortIndex MeshB.Ports.VoltageGap.RWGPortIndex + NoOfRWGs];

        Mesh.tri         = [Mesh.tri; MeshB.tri + NoOfNodes];
        Mesh.r1          = [Mesh.r1; MeshB.r1];
        Mesh.r2          = [Mesh.r2; MeshB.r2];
        Mesh.r3          = [Mesh.r3; MeshB.r3];
        Mesh.rc          = [Mesh.rc; MeshB.rc];
        Mesh.rCommonEdge = [Mesh.rCommonEdge; MeshB.rCommonEdge];
        Mesh.l           = [Mesh.l; MeshB.l];
        Mesh.RWG         = [Mesh.RWG; [MeshB.RWG(:, [1 2 3 4]) + NoOfNodes MeshB.RWG(:, [5 6]) + NoOfTri]];
        Mesh.CellSize    = [Mesh.CellSize; MeshB.CellSize];

        Index = MeshB.TriFromPolygonNo ~= 0;
        MeshB.TriFromPolygonNo(Index) = MeshB.TriFromPolygonNo(Index) + NoOfPolygons;
        Mesh.TriFromPolygonNo = [Mesh.TriFromPolygonNo; MeshB.TriFromPolygonNo];

        Mesh.A      = [Mesh.A; MeshB.A];
        Mesh.Normal = [Mesh.Normal; MeshB.Normal];
    end
end
