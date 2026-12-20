function InternalNodes3D = GenerateAllPolygonInternalNodes(Polygons, CellSize, RotationMatrices)
% GenerateAllPolygonInternalNodes  Sample each polygon interior in its local plane.

    NoOfPolygons    = Polygons(end, end);
    InternalNodes3D = [];
    for n = 1:NoOfPolygons
        RotationMatrix        = RotationMatrices(:, :, n);
        PolygonIndex          = find(Polygons(:, 4) == n);
        NoOfPolygonVertices3D = size(PolygonIndex, 1);
        PolygonVertices3D     = Polygons(PolygonIndex, 1:3);
        r1                    = PolygonVertices3D(1, :);
        Vertices2D            = (RotationMatrix * (PolygonVertices3D - repmat(r1, NoOfPolygonVertices3D, 1)).').';
        if ~isscalar(CellSize)
            InternalVertices2D = GenerateInternalNodes(Vertices2D, CellSize(n));
        else
            InternalVertices2D = GenerateInternalNodes(Vertices2D, CellSize);
        end
        NoOfVertices2D = size(InternalVertices2D, 1);
        if NoOfVertices2D
            InternalVertices3D = (RotationMatrix \ InternalVertices2D.').' + repmat(r1, NoOfVertices2D, 1);
            InternalNodes3D    = [InternalNodes3D; InternalVertices3D n * ones(size(InternalVertices3D, 1), 1)];
        end
    end
end
