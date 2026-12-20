function [UnitCell, Array] = MeshArray(Const, UnitCell, Array)
% MeshArray  Mesh the unit cell types and translate them to the array positions.

    Tol = 1e-15;

    disp(' ');
    disp('Efficient meshing of the entire structure:');
    NumberOfUnitCellTypes = numel(UnitCell);
    disp(['1) Meshing ' num2str(NumberOfUnitCellTypes) ' user-defined unit cell(s) ...']);
    for UnitCellType = 1:NumberOfUnitCellTypes

        % Mesh the unit cell.
        Geom                     = struct();
        Mesh                     = struct();
        NumberOfUnitCellPolygons = size(UnitCell(UnitCellType).Polygons, 1);
        if NumberOfUnitCellPolygons % Else unit cell mesh is assumed to be already known (e.g. CST imported)
            Geom.Polygons = UnitCell(UnitCellType).Polygons;
            Geom.ResolutionBoundaryNodes = UnitCell(UnitCellType).ResolutionBoundaryNodes;
            Mesh.CellSize = UnitCell(UnitCellType).CellSize;
            Geom.Ports.VoltageGap.Pos = UnitCell(UnitCellType).Ports.VoltageGap.Pos;
            [Mesh, Geom, ~] = MeshGeometry(Mesh, Geom, Const);
        else
            Geom = UnitCell(UnitCellType).Geom;
            Mesh = UnitCell(UnitCellType).Mesh;
            Geom.Polygons = [];
            Geom.ResolutionBoundaryNodes = [];
            Mesh.CellSize = [];
            Geom.Ports.VoltageGap.Pos = UnitCell(UnitCellType).Ports.VoltageGap.Pos;
            Mesh.r1 = Geom.Nodes(Mesh.tri(:, 1), :);
            Mesh.r2 = Geom.Nodes(Mesh.tri(:, 2), :);
            Mesh.r3 = Geom.Nodes(Mesh.tri(:, 3), :);
            Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
            [Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);
        end
        % Orient the normals towards the cavity.
        BoxCenter          = (min(Mesh.rc, [], 1) + max(Mesh.rc, [], 1)) / 2;
        BoxCenter(3)       = -Tol;
        VecFromCenterToRCs = Mesh.rc - BoxCenter;
        DotProduct         = sum(VecFromCenterToRCs .* Mesh.Normal, 2);
        TriIndices         = DotProduct > 0;
        Mesh               = SwapNormalsTris(Const, Geom, Mesh, TriIndices);

        % SwapNormalsTris has already rebuilt the RWGs.
        JunctionRWGs = Mesh.JunctionRWGs;
        Mesh         = GetRWGCommonEdgeLengths(Geom, Mesh);
        Mesh         = GetCommonEdgeCenters(Geom, Mesh);
        [Mesh, Geom] = DefinePortPolarityUniquely(Mesh, Geom);

        % Aperture triangles lie in the plane z = 0.
        zCoorTris     = reshape(Geom.Nodes(Mesh.tri, 3), size(Mesh.tri));
        Aperture.Tris = find(sum((zCoorTris < Tol) & (zCoorTris > -Tol), 2) == 3);
        Aperture.RWGs = find(ismember(Mesh.RWG(:, 5), Aperture.Tris) & ismember(Mesh.RWG(:, 6), Aperture.Tris));

        UnitCell(UnitCellType).Mesh            = Mesh;
        UnitCell(UnitCellType).Geom            = Geom;
        UnitCell(UnitCellType).JunctionRWGs    = JunctionRWGs;
        UnitCell(UnitCellType).Aperture.Tris   = Aperture.Tris;
        UnitCell(UnitCellType).Aperture.RWGs   = Aperture.RWGs;

    end

    NoOfArrayUnitCells = max(Array.NeighboringUnitCells);
    disp(['2) Fast meshing of ' num2str(NoOfArrayUnitCells) ' array unit cell(s) exploiting translation symmetry ...']);
    Polygons                = zeros(0, 4);
    Nodes                   = [];
    tri                     = [];
    RWG                     = [];
    rCommonEdge             = [];
    ResolutionBoundaryNodes = [];
    CellSize                = [];
    l                       = [];
    A                       = [];
    Normal                  = [];
    PortPositions           = [];
    Array.ApertureRWGs      = [];
    Array.ApertureTris      = [];
    for UnitCellNo = 1:NoOfArrayUnitCells
        % A type can occur once or at several translated positions.
        BaseUnitCellNo = Array.NeighboringUnitCellTypes(UnitCellNo, 1);
        Mesh           = UnitCell(BaseUnitCellNo).Mesh;
        Geom           = UnitCell(BaseUnitCellNo).Geom;
        Offset         = Array.UnitCellPositions(UnitCellNo, :);

        NodeOffset = size(Nodes, 1);
        Array.UnitCell(UnitCellNo).ApertureRWGs = UnitCell(BaseUnitCellNo).Aperture.RWGs + size(RWG, 1);
        Array.UnitCell(UnitCellNo).ApertureTris = UnitCell(BaseUnitCellNo).Aperture.Tris + size(tri, 1);
        Array.ApertureRWGs = [Array.ApertureRWGs; Array.UnitCell(UnitCellNo).ApertureRWGs];
        Array.ApertureTris = [Array.ApertureTris; Array.UnitCell(UnitCellNo).ApertureTris];

        RWG                     = [RWG; Mesh.RWG(:, 1:4) + size(Nodes, 1)  Mesh.RWG(:, 5:6) + size(tri, 1)];
        rCommonEdge             = [rCommonEdge; Mesh.rCommonEdge + Offset];
        Nodes                   = [Nodes; Geom.Nodes + Offset];
        ResolutionBoundaryNodes = [ResolutionBoundaryNodes; Geom.ResolutionBoundaryNodes];
        CellSize                = [CellSize; Mesh.CellSize];
        l                       = [l; Mesh.l];
        A                       = [A; Mesh.A];
        Normal                  = [Normal; Mesh.Normal];
        if ~isempty(Geom.Polygons)
            PolygonOffset = max([0; Polygons(:, 4)]);
            Polygons      = [Polygons; Geom.Polygons(:, 1:3) + Offset Geom.Polygons(:, 4) + PolygonOffset];
        end
        tri = [tri; Mesh.tri + NodeOffset];
        if ~isempty(Geom.Ports.VoltageGap.Pos)
            PortPositions = [PortPositions; Geom.Ports.VoltageGap.Pos + Offset];
        end
    end

    Array.Geom.Polygons = Polygons;
    Array.Mesh.tri = tri;
    Array.Mesh.r1 = Nodes(tri(:, 1), :);
    Array.Mesh.r2 = Nodes(tri(:, 2), :);
    Array.Mesh.r3 = Nodes(tri(:, 3), :);
    Array.Mesh.rc = (Array.Mesh.r1 + Array.Mesh.r2 + Array.Mesh.r3) / 3;
    Array.Mesh.A = A;
    Array.Mesh.Normal = Normal;
    Array.Geom.Nodes = Nodes;
    Array.Geom.ResolutionBoundaryNodes = ResolutionBoundaryNodes;
    Array.Mesh.CellSize = CellSize;
    Array.Mesh.RWG = RWG;
    Array.Mesh.l = l;
    Array.Mesh.rCommonEdge = rCommonEdge;
    Array.Geom.Ports.VoltageGap.Pos = PortPositions;
end
