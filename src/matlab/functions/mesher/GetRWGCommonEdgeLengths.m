function Mesh = GetRWGCommonEdgeLengths(Geom, Mesh)
% GetRWGCommonEdgeLengths  Compute the length of each RWG common edge.

    Diff   = Geom.Nodes(Mesh.RWG(:, 2), :) - Geom.Nodes(Mesh.RWG(:, 4), :);
    Mesh.l = sqrt(Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2);

end
