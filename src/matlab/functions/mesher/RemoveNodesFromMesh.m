function [Tri, Nodes] = RemoveNodesFromMesh(Tri, Nodes, RedundantNodeIndices)
% RemoveNodesFromMesh  Remove nodes and incident triangles and renumber the remaining nodes.

    % 22-Oct-2010 Rob Maaskant, ASTRON

    Index1 = 1:size(Nodes, 1);
    Index2 = Index1;
    Index1(RedundantNodeIndices) = [];
    Index2(Index1) = 1:length(Index1);
    Nodes(RedundantNodeIndices, :) = [];
    [Rows, ~] = find(ismember(Tri, RedundantNodeIndices));
    Tri(unique(Rows), :) = [];
    Tri = Index2(Tri);
end
