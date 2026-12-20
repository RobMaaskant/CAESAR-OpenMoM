function TriIndices = tsearch3D(Tri, Nodes, NodesUnderTest)
% tsearch3D  Return the triangles containing each point, with zero padding for shorter rows.

    r1 = Nodes(Tri(:, 1), :);
    r2 = Nodes(Tri(:, 2), :);
    r3 = Nodes(Tri(:, 3), :);

    [~, N] = AreaNormalTriangle(r1, r2, r3);

    Tol = 1e-10;
    P   = r2 - r1;
    Q   = r3 - r1;
    Det = P(:, 1) .* (Q(:, 2) .* N(:, 3) - Q(:, 3) .* N(:, 2)) - ...
            Q(:, 1) .* (P(:, 2) .* N(:, 3) - P(:, 3) .* N(:, 2)) + ...
            N(:, 1) .* (P(:, 2) .* Q(:, 3) - P(:, 3) .* Q(:, 2));
    A11 = (Q(:, 2) .* N(:, 3) - Q(:, 3) .* N(:, 2));
    A12 = (N(:, 1) .* Q(:, 3) - N(:, 3) .* Q(:, 1));
    A13 = (Q(:, 1) .* N(:, 2) - Q(:, 2) .* N(:, 1));
    A21 = (N(:, 2) .* P(:, 3) - N(:, 3) .* P(:, 2));
    A22 = (P(:, 1) .* N(:, 3) - P(:, 3) .* N(:, 1));
    A23 = (N(:, 1) .* P(:, 2) - N(:, 2) .* P(:, 1));
    A31 = (P(:, 2) .* Q(:, 3) - P(:, 3) .* Q(:, 2));
    A32 = (Q(:, 1) .* P(:, 3) - Q(:, 3) .* P(:, 1));
    A33 = (P(:, 1) .* Q(:, 2) - P(:, 2) .* Q(:, 1));

    TriIndices = [];
    for n = 1:size(NodesUnderTest, 1)
        NodeUnderTest = NodesUnderTest(n, :);
        R = [NodeUnderTest(1) - r1(:, 1) NodeUnderTest(2) - r1(:, 2) ...
           NodeUnderTest(3) - r1(:, 3)];
        Alpha   = (A11 .* R(:, 1) + A12 .* R(:, 2) + A13 .* R(:, 3)) ./ Det;
        Beta    = (A21 .* R(:, 1) + A22 .* R(:, 2) + A23 .* R(:, 3)) ./ Det;
        Gamma   = (A31 .* R(:, 1) + A32 .* R(:, 2) + A33 .* R(:, 3)) ./ Det;
        Indices = find((Alpha >= -Tol) & (Alpha <= 1 + Tol) & ...
                     (Beta >= -Tol) & (Beta <= 1 + Tol - Alpha) & (abs(Gamma) <= Tol)).';
        TriIndices(n, 1:length(Indices)) = Indices;
    end
end
