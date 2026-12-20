function [J, TriIndices] = GetCurCentroids(Geom, Mesh, In, RWGIndices)
% GetCurCentroids  Evaluate the surface current at active triangle centroids.

    % TriIndices maps the nonzero rows of J back to the full mesh.
    In = In(:);
    if numel(In) ~= numel(RWGIndices)
        error('Specify one current coefficient per RWG.');
    end
    J        = zeros(size(Mesh.rc, 1), 3);
    RhoPlus  = Mesh.rc(Mesh.RWG(RWGIndices, 5), :)    - Geom.Nodes(Mesh.RWG(RWGIndices, 1), :);
    RhoMinus = Geom.Nodes(Mesh.RWG(RWGIndices, 3), :) - Mesh.rc(Mesh.RWG(RWGIndices, 6), :);

    APlus  = Mesh.A(Mesh.RWG(RWGIndices, 5));
    Aminus = Mesh.A(Mesh.RWG(RWGIndices, 6));

    JTemp1 = repmat(Mesh.l(RWGIndices) .* In ./ (2 * APlus), 1, 3) .* RhoPlus;
    JTemp2 = repmat(Mesh.l(RWGIndices) .* In ./ (2 * Aminus), 1, 3) .* RhoMinus;

    for n = 1:length(RWGIndices)
        J(Mesh.RWG(RWGIndices(n), 5), :) = J(Mesh.RWG(RWGIndices(n), 5), :) + JTemp1(n, :);
        J(Mesh.RWG(RWGIndices(n), 6), :) = J(Mesh.RWG(RWGIndices(n), 6), :) + JTemp2(n, :);
    end

    TriIndices        = (1:size(J, 1)).';
    Index             = all(J == 0, 2);
    J(Index, :)       = [];
    TriIndices(Index) = [];
end
