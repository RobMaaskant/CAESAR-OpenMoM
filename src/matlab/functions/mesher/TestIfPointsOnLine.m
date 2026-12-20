function Test = TestIfPointsOnLine(r1, r2, r3)
% TestIfPointsOnLine  Test whether three Cartesian points are collinear.

    Tol  = 1e-10;
    a    = r2 - r1;
    b    = r3 - r1;
    Test = norm(cross(a, b)) <= Tol * norm(a) * norm(b);
end
