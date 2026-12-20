function CommonNodes3D = GenerateAllPolygonConnectionNodes(Polygons, BoundaryNodes3D, RotationMatrices)
% GenerateAllPolygonConnectionNodes  Find boundary nodes that also lie on another polygon.

    % 22-Oct-2010 Rob Maaskant, ASTRON
    % 16-Sep-2013 Rob Maaskant, Chalmers; speed-up by removing loops

    NoOfPolygons  = Polygons(end, end);
    CommonNodes3D = [];

    Vec    = [0.913375856139019 0.632359246225410 0];
    Normal = Vec / norm(Vec, 2) * 1E-10;

    for m = 1:NoOfPolygons
        Vertices3D     = Polygons(Polygons(:, 4) == m, 1:3);
        r1             = Vertices3D(1, :);
        RotationMatrix = RotationMatrices(:, :, m);
        Vertices2D     = (RotationMatrix * (Vertices3D - repmat(r1, size(Vertices3D, 1), 1)).').';

        BN   = BoundaryNodes3D(BoundaryNodes3D(:, 4) ~= m, [1 2 3]);
        BN2D = (RotationMatrix * (BN - repmat(r1, size(BN, 1), 1)).').';
        x    = BN2D(abs(BN2D(:, 3)) < 1e-10, 1);
        y    = BN2D(abs(BN2D(:, 3)) < 1e-10, 2);

        if size(Vertices2D, 1) >= 3
            IN1 = inpolygon(x, y, Vertices2D(:, 1) + Normal(1), Vertices2D(:, 2) + Normal(2));
            IN2 = inpolygon(x, y, Vertices2D(:, 1) - Normal(1), Vertices2D(:, 2) - Normal(2));
            IN3 = inpolygon(x, y, Vertices2D(:, 1) + Normal(1), Vertices2D(:, 2) - Normal(2));
            IN4 = inpolygon(x, y, Vertices2D(:, 1) - Normal(1), Vertices2D(:, 2) + Normal(2));
            IN5 = inpolygon(x, y, Vertices2D(:, 1), Vertices2D(:, 2));
            IN  = IN1 | IN2 | IN3 | IN4 | IN5;
        else
            IN = inpolygon(x, y, Vertices2D(:, 1), Vertices2D(:, 2));
        end

        Vertices2D          = [x(IN) y(IN) zeros(nnz(IN), 1)];
        [NoOfVertices2D, ~] = size(Vertices2D);

        if NoOfVertices2D
            Vertices3D    = (RotationMatrix \ Vertices2D.').' + repmat(r1, NoOfVertices2D, 1);
            CommonNodes3D = [CommonNodes3D; Vertices3D m * ones(size(Vertices3D, 1), 1)];
        end

    end
end
