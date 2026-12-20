function [Mesh, Geom] = GenerateNearFieldMesh(rObserv, L)
% GenerateNearFieldMesh  Build three orthogonal test RWGs at each observation point.

    % 25-Aug-2025 Rob Maaskant, Chalmers

    x_hat = repmat([1 0 0], size(rObserv, 1), 1);
    y_hat = repmat([0 1 0], size(rObserv, 1), 1);
    z_hat = repmat([0 0 1], size(rObserv, 1), 1);

    NearFieldPoints = [rObserv - L / 2 * x_hat
                       rObserv - L / 4 * y_hat
                       rObserv + L / 2 * x_hat
                       rObserv + L / 4 * y_hat]; % For x-polarized RWGs
    N                 = size(rObserv, 1);
    Index             = reshape(1:4 * N, N, 4);
    NearFieldTrisTemp = [Index(:, [1 2 4]); Index(:, [2 3 4])];
    NearFieldRWGsTemp = [Index (1:N).' (N + 1:2 * N).'];
    NearFieldRWGs     = NearFieldRWGsTemp;
    NearFieldTris     = NearFieldTrisTemp;

    NearFieldRWGs = [NearFieldRWGs; NearFieldRWGsTemp(:, 1:4) + size(NearFieldPoints, 1) ...
                     NearFieldRWGsTemp(:, 5:6) + size(NearFieldTris, 1)];
    NearFieldTris   = [NearFieldTris; NearFieldTrisTemp + size(NearFieldPoints, 1)];
    NearFieldPoints = [NearFieldPoints
                       rObserv - L / 2 * y_hat
                       rObserv - L / 4 * x_hat
                       rObserv + L / 2 * y_hat
                       rObserv + L / 4 * x_hat]; % For y-polarized RWGs

    NearFieldRWGs = [NearFieldRWGs; NearFieldRWGsTemp(:, 1:4) + size(NearFieldPoints, 1) ...
                     NearFieldRWGsTemp(:, 5:6) + size(NearFieldTris, 1)];
    NearFieldTris   = [NearFieldTris; NearFieldTrisTemp + size(NearFieldPoints, 1)];
    NearFieldPoints = [NearFieldPoints
                       rObserv - L / 2 * z_hat
                       rObserv - L / 4 * x_hat
                       rObserv + L / 2 * z_hat
                       rObserv + L / 4 * x_hat]; % For z-polarized RWGs

    Mesh.RWG = NearFieldRWGs;

    Mesh.tri = NearFieldTris;
    Mesh.rCommonEdge = [rObserv; rObserv; rObserv];
    Mesh.r1 = NearFieldPoints(NearFieldTris(:, 1), :);
    Mesh.r2 = NearFieldPoints(NearFieldTris(:, 2), :);
    Mesh.r3 = NearFieldPoints(NearFieldTris(:, 3), :);
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    Mesh.CellSize = [];
    Geom.ResolutionBoundaryNodes = [];
    Geom.Ports.VoltageGap.Pos = [];
    Geom.Polygons = [];
    Mesh.Ports.VoltageGap.RWGPortIndex = [];
    Mesh.ApertureRWGs = [];
    Geom.Nodes = NearFieldPoints;
    % Use the stored coordinates to retain precision for distant probes.
    Mesh                  = GetRWGCommonEdgeLengths(Geom, Mesh);
    Geom.PortPosition     = [];
    Mesh.TriFromPolygonNo = zeros(size(Mesh.tri, 1), 1);
    [Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);
end
