function Mesh = GetCommonEdgeCenters(Geom, Mesh)
% GetCommonEdgeCenters  Compute the midpoint of each RWG common edge.

    Mesh.rCommonEdge = (Geom.Nodes(Mesh.RWG(:, 2), :) + Geom.Nodes(Mesh.RWG(:, 4), :)) / 2;

end
