function [Mesh, Geom] = DefinePortPolarityUniquely(Mesh, Geom)
% DefinePortPolarityUniquely  Select the closest edge to each port and orient its RWG.

    RWG   = Mesh.RWG;
    Ports = Geom.Ports.VoltageGap.Pos;

    rCommonEdge = Mesh.rCommonEdge;

    if ~isempty(Ports) && isempty(RWG)
        error('The mesh has no interior edge for a voltage gap.');
    end
    RWGPortIndex = zeros(1, size(Ports, 1));

    NumberOfPorts = size(Ports, 1);
    for n = 1:NumberOfPorts
        rDiff           = rCommonEdge - repmat(Ports(n, 1:3), size(rCommonEdge, 1), 1);
        [~, Index]      = min(sqrt(rDiff(:, 1).^2 + rDiff(:, 2).^2 + rDiff(:, 3).^2));
        RWGPortIndex(n) = Index;
        PolarityVector  = Geom.Nodes(RWG(Index, 3), :) - Geom.Nodes(RWG(Index, 1), :);
        % Keep the original axis and diagonal polarity conventions.
        if nnz(PolarityVector) == 1
            Flip = sum(PolarityVector) < 0;
        else
            Flip = any(PolarityVector(1:2) < 0);
        end
        if Flip
            RWG(Index, [1 3 5 6]) = RWG(Index, [3 1 6 5]);
        end
    end
    Mesh.RWG = RWG;
    Mesh.Ports.VoltageGap.RWGPortIndex = RWGPortIndex;
end
