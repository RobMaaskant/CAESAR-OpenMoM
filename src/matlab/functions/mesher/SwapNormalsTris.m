function MeshOut = SwapNormalsTris(Const, GeomIn, MeshIn, TriIndices)
% SwapNormalsTris  Reverse the winding of selected triangles and rebuild their RWGs.

    MeshOut = MeshIn;
    Nodes = GeomIn.Nodes;
    MeshOut.tri(TriIndices, [1 2 3]) = MeshIn.tri(TriIndices, [1 3 2]);
    MeshOut.r1 = Nodes(MeshOut.tri(:, 1), :);
    MeshOut.r2 = Nodes(MeshOut.tri(:, 2), :);
    MeshOut.r3 = Nodes(MeshOut.tri(:, 3), :);
    [~, MeshOut.Normal] = AreaNormalTriangle(MeshOut.r1, MeshOut.r2, MeshOut.r3);
    [RWG, JunctionRWGs] = BuildListOfRWG(Nodes, MeshOut.tri);
    MeshOut.RWG = [RWG; JunctionRWGs];
    MeshOut.JunctionRWGs = size(RWG, 1) + (1:size(JunctionRWGs, 1));
end
