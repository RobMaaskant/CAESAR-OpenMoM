function [Area, UnitNormal] = AreaNormalTriangle(r1, r2, r3)
% AreaNormalTriangle  Return areas and unit normals for corresponding rows of vertices.

    Normal              = VectorProduct(r2 - r1, r3 - r1);
    LengthNormal        = sqrt(Normal(:, 1).^2 + Normal(:, 2).^2 + Normal(:, 3).^2);
    Area                = 0.5 * LengthNormal;
    Index               = LengthNormal == 0;
    LengthNormal(Index) = 1;
    UnitNormal          = Normal ./ LengthNormal;
end
