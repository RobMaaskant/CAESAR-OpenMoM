function tri = Mesh2DPolygon(x, y, EdgeConstraints)
% Mesh2DPolygon  Triangulate a polygon subject to its boundary constraints.

    DT = delaunayTriangulation(x, y, EdgeConstraints);

    IN  = isInterior(DT);
    tri = DT.ConnectivityList(IN, :);
end
