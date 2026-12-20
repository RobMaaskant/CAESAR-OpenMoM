function [Normal, varargout] = NormalOfPolygon(Vertices)
% NormalOfPolygon  Find a unit normal using the first noncollinear vertex triple.

    if size(Vertices, 1) < 3
        error('A polygon requires at least three vertices.');
    end
    r1   = Vertices(1, 1:3);
    r2   = Vertices(2, 1:3);
    r3   = Vertices(3, 1:3);
    m    = 3;
    Test = TestIfPointsOnLine(r1, r2, r3);
    while Test
        if m == size(Vertices, 1)
            error('The polygon has repeated or collinear vertices.');
        end
        m    = m + 1;
        r3   = Vertices(m, 1:3);
        Test = TestIfPointsOnLine(r1, r2, r3);
    end
    ra        = r2 - r1;
    rb        = r3 - r1;
    Normal    = VectorProduct(ra, rb);
    Normal    = Normal ./ norm(Normal, 2);
    varargout = {r1, r2, r3};
end
