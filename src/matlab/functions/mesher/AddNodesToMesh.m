function [Tri, TriFromPolygonNo, Nodes, varargout] = ...
    AddNodesToMesh(Tri, TriFromPolygonNo, Nodes, NodesToBeAdded, varargin)
% AddNodesToMesh  Split triangles at new nodes and retain the parent polygon numbers.

    % With eight inputs, update the RWG structure in the fifth argument.
    % The final three legacy ground-plane parameters are unused.
    if nargin ~= 4 && nargin ~= 8
        error('Use four inputs or the legacy eight-input form.');
    end
    for n = 1:size(NodesToBeAdded, 1)
        Node      = NodesToBeAdded(n, :);
        Indices   = tsearch3D(Tri, Nodes, Node);
        Triangles = Tri(Indices, :);
        Diff      = [Nodes(:, 1) - Node(1) Nodes(:, 2) - Node(2) Nodes(:, 3) - Node(3)];
        NodeIndex = find((Diff(:, 1).^2 + Diff(:, 2).^2 + Diff(:, 3).^2) < 1e-20);
        if isempty(NodeIndex)
            if isempty(Indices)
                continue
            end
            Nodes     = [Nodes; Node];
            NodeIndex = size(Nodes, 1);
        else
            [Rows, ~]          = find(Triangles == NodeIndex);
            Triangles(Rows, :) = [];
            Indices(Rows)      = [];
        end
        if ~isempty(Indices)
            % Keep the parent orientation and one polygon label per child.
            Edges = [Triangles(:, [1 2]); Triangles(:, [2 3]); Triangles(:, [3 1])];
            ExtraTriangles = [repmat(NodeIndex, size(Edges, 1), 1) Edges];
            PolygonNo = repmat(reshape(TriFromPolygonNo(Indices), [], 1), 3, 1);
            r1 = Nodes(ExtraTriangles(:, 1), :);
            r2 = Nodes(ExtraTriangles(:, 2), :);
            r3 = Nodes(ExtraTriangles(:, 3), :);
            A = AreaNormalTriangle(r1, r2, r3);
            Keep = A > 32 * eps(max(sum((r2 - r3).^2, 2)));
            ExtraTriangles = ExtraTriangles(Keep, :);
            PolygonNo = PolygonNo(Keep);
            RedundantTriangles = Indices;
            Tri = [Tri; ExtraTriangles];
            TriFromPolygonNo = [TriFromPolygonNo; PolygonNo];
            Tri(RedundantTriangles, :) = [];
            TriFromPolygonNo(RedundantTriangles, :) = [];
        end
    end

    if nargin == 8
        RWGStruct           = varargin{1};
        Geom.Nodes          = Nodes;
        [RWG, JunctionRWGs] = BuildListOfRWG(Nodes, Tri);
        RWGStruct.RWG       = [RWG; JunctionRWGs];
        RWGStruct           = GetRWGCommonEdgeLengths(Geom, RWGStruct);
        RWGStruct           = GetCommonEdgeCenters(Geom, RWGStruct);
        varargout           = {RWGStruct};
    end
end
