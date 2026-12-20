function InternalNodes = GenerateInternalNodes(Vertices, CellSize)
% GenerateInternalNodes  Return grid points strictly inside a planar polygon.

    validateattributes(CellSize, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
    PolygonMaxX = max(Vertices(:, 1));
    PolygonMinX = min(Vertices(:, 1));
    PolygonMaxY = max(Vertices(:, 2));
    PolygonMinY = min(Vertices(:, 2));

    [X, Y] = ndgrid(PolygonMinX:CellSize:PolygonMaxX, ...
                 PolygonMinY:CellSize:PolygonMaxY);

    x = X(:);
    y = Y(:);

    [IN, ON]      = inpolygon(x, y, Vertices(:, 1), Vertices(:, 2));
    IndexInside   = IN & ~ON;
    x             = x(IndexInside);
    y             = y(IndexInside);
    z             = zeros(size(x, 1), 1);
    InternalNodes = [x y z];

    if ~isempty(InternalNodes)
        IN1 = inpolygon(InternalNodes(:, 1) + 1e-10, InternalNodes(:, 2) + 1e-10, ...
                      Vertices(:, 1), Vertices(:, 2));
        IN2 = inpolygon(InternalNodes(:, 1) - 1e-10, InternalNodes(:, 2) - 1e-10, ...
                      Vertices(:, 1), Vertices(:, 2));
        InternalNodes(IN1 ~= IN2, :) = [];
    end
end
