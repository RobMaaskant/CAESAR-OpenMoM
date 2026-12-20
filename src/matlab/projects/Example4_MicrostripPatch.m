%% Example 4 - Microstrip-fed patch on a finite grounded dielectric
% Run CompileAll once in src/c/mex. Lengths are in metres, voltages are
% peak phasors and the time convention is exp(+jwt).
%
% The microstrip case uses the same dimensions and reference plane as
% the companion HFSS model. Two further cases use the supplied boards.
% Only the CAESAR MATLAB functions and compiled MEX files are required.

src = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(src, 'matlab', 'functions')), fullfile(src, 'c', 'mex'));

%% Geometry and material
P = LoadConstants;
P.eta = P.Eta0;
Model = 'Microstrip';      % 'Microstrip', 'Probe' or 'Strip'
if strcmp(Model, 'Microstrip')
    N = 6;                 % Use 4 for a quicker run, 6 for the comparison.
else
    N = 4;
end
Zref = 50;                % Reference impedance [ohm]

if strcmp(Model, 'Microstrip')
    f0     = 5e9;
    P.W    = 24e-3;
    P.L    = 19.3e-3;
    P.h    = 1.575e-3;
    P.B    = 46e-3;
    P.er   = 2.2;
    P.loss = 0.0009;
    P.w    = 1.6e-3;       % Width of the microstrip transformer
    P.y    = -20.85e-3;    % 11.2 mm from the patch edge
elseif strcmp(Model, 'Probe')
    % The plane-wave example did not specify a feed.
    f0     = 5e9;
    P.W    = 19.89e-3;
    P.L    = 15.69e-3;
    P.h    = 0.8128e-3;
    P.B    = 2.5 * P.L;      % Side length of the square board
    P.er   = 3.55;
    P.loss = 0.0021;
    P.w    = 1.2e-3;       % Assumed ribbon width
    P.y    = -P.L / 4;       % Feed offset from patch centre, x = 0
elseif strcmp(Model, 'Strip')
    f0     = 10e9;
    P.W    = 2e-3;
    P.L    = 4e-3;         % Original strip and patch together
    P.h    = 1.5e-3;
    P.B    = 6e-3;
    P.er   = 4.8;
    P.loss = 0.025;
    P.w    = P.W;
    P.y    = -P.L / 2;
else
    error('Unknown model.');
end
P.micro = strcmp(Model, 'Microstrip');
P.strip = strcmp(Model, 'Strip');

%% Mesh the board, conductor surfaces and vertical feed
[Geom, Mesh] = PatchMesh(P, N);
a = max(Mesh.l);
% Distance limit, observation order, source order and singular terms.
P.plan = [0.85 * a, 64, 7, 3
          1.80 * a,  7, 7, 2
          Inf,  3, 3, 0];
fprintf('%d triangles, %d unknowns\n', size(Mesh.tri, 1), ...
        size(Mesh.RWG, 1) + numel(Mesh.PEC) + numel(Mesh.Diel));

%% Excitation and input impedance
% Apply 1 V across the microstrip port sheet. The two ribbon models
% instead have a 1 V delta gap at half the height of the ribbon.
% Add frequencies here for a direct sweep. The fields below use f0.
OtherGHz = [];             % Optional sweep. One full solution per frequency.
Freq = unique([f0, 1e9 * OtherGHz]);
Zin = zeros(size(Freq));
for m = 1:numel(Freq)
    fprintf('Solving at %.4f GHz ...\n', Freq(m) / 1e9);
    Solution = SolvePatch(P, Geom, Mesh, Freq(m));
    Zin(m) = Solution.Zin;
    if Freq(m) == f0
        S = Solution;
    end
end
S11 = (Zin - Zref) ./ (Zin + Zref);
fprintf('Frequency [GHz]    Zin [ohm]                 S11 [dB]\n');
fprintf('%10.4f       %9.4f %+.4fj      %9.3f\n', ...
        [Freq(:) / 1e9 real(Zin(:)) imag(Zin(:)) 20 * log10(abs(S11(:)))].');

%% Physical metal currents and radiation pattern
% Surface equivalence uses opposite signs for the two regions. The
% conductor current is the difference of the two stored traces.
[J, active] = GetCurCentroids(Geom, Mesh, S.Jmetal, 1:numel(S.Jmetal));
Jmetal = zeros(size(Mesh.rc));
Jmetal(active, :) = J;
ShowPatch(Geom, Mesh, Jmetal, f0);

theta = (-180:180).';
s = sind(theta);
c = cosd(theta);
zero = zeros(size(theta));
Directions = [zero s c; s zero c];       % yz (E) and xz (H) cuts
[Gain, Efficiency, Prad] = Radiation(P, Geom, Mesh, S, f0, Directions);
Gain = reshape(Gain, [], 2);
G0 = Gain(theta == 0, 1);
Mismatch = 1 - abs((S.Zin - Zref) / (S.Zin + Zref))^2;
fprintf('Input power %.5f mW, radiated power %.5f mW\n', 1e3 * S.Pin, 1e3 * Prad);
fprintf('Radiated / accepted power %.2f%%, broadside directivity %.3f dBi\n', ...
        100 * Efficiency, 10 * log10(G0 / Efficiency));
fprintf('Broadside gain %.3f dBi, realized gain %.3f dBi\n', ...
        10 * log10(G0), 10 * log10(G0 * Mismatch));
fprintf('Relative linear solve residual %.3g\n', S.residual);
% With a lossless substrate the ratio Prad/Pin should converge to one.
% For a lossy substrate the deficit also includes discretization error.
if P.loss == 0
    fprintf('Lossless power imbalance %.3f%%\n', 100 * (1 - Efficiency));
end

figure('Color', 'w', 'Name', 'Patch gain');
plot(theta, 10 * log10(max(Gain, 1e-8)), 'LineWidth', 1.6);
xlim([-180 180]);
xticks(-180:45:180);
grid on;
xlabel('Angle from +z [deg]');
ylabel('Gain [dBi]');
legend('E plane (yz)', 'H plane (xz)', 'Location', 'best');
title(sprintf('Total gain at %.3f GHz', f0 / 1e9));

if numel(Freq) > 1
    figure('Color', 'w', 'Name', 'Input characteristics');
    tiledlayout(2, 1);
    nexttile;
    plot(Freq / 1e9, [real(Zin(:)) imag(Zin(:))], '.-', 'LineWidth', 1.5);
    grid on;
    ylabel('Impedance [\Omega]');
    legend('Resistance', 'Reactance');
    nexttile;
    plot(Freq / 1e9, 20 * log10(abs(S11)), '.-', 'LineWidth', 1.5);
    grid on;
    xlabel('Frequency [GHz]');
    ylabel('|S_{11}| [dB]');
end

%% Optional comparison with the supplied HFSS exports
% Put the HFSS folder beside this file to overlay the 5 GHz reference.
folder = fullfile(fileparts(mfilename('fullpath')), 'HFSS');
if P.micro && isfile(fullfile(folder, 'HFSS_gain.csv')) && ...
        isfile(fullfile(folder, 'HFSS_port.csv')) && f0 == 5e9
    A = readmatrix(fullfile(folder, 'HFSS_port.csv'));
    D = readmatrix(fullfile(folder, 'HFSS_gain.csv'));
    Ref = [D(D(:, 2) == 90, 4) D(D(:, 2) == 0, 4)];
    fprintf('HFSS reference at 5 GHz: %.3f %+.3fj ohm, %.3f dBi broadside\n', ...
            A(1, 2), A(1, 3), Ref(theta == 0, 1));
    figure('Color', 'w', 'Name', 'HFSS comparison', 'Position', [40 60 1050 510]);
    tiledlayout(1, 2, 'TileSpacing', 'compact');
    names = {'E plane (yz)', 'H plane (xz)'};
    for j = 1:2
        nexttile;
        plot(theta, 10 * log10(Gain(:, j)), 'LineWidth', 1.8);
        hold on;
        plot(theta, Ref(:, j), '--', 'LineWidth', 1.6);
        grid on;
        xlim([-180 180]);
        xticks(-180:60:180);
        xlabel('Angle from +z [deg]');
        ylabel('Gain [dBi]');
        legend('CAESAR', 'HFSS', 'Location', 'best');
        title(names{j});
    end
end

%% Local functions
function [Geom, Mesh] = PatchMesh(P, N)
    % Match opposite faces and split the substrate surface at all metal edges.
    W = P.W;
    L = P.L;
    h = P.h;
    B = P.B;
    w = P.w;
    validateattributes(N, {'numeric'}, {'scalar', 'integer', 'positive', 'even'});
    if P.micro
        x = unique([-linspace(W / 2, B / 2, N + 1), -linspace(w / 2, W / 2, N + 1), ...
                    linspace(w / 2, W / 2, N + 1), linspace(W / 2, B / 2, N + 1)]);
        y = unique([linspace(-B / 2, P.y, 2), linspace(P.y, -L / 2, N + 1), ...
                    linspace(-L / 2, L / 2, 2 * N + 1), linspace(L / 2, B / 2, N + 1)]);
    elseif P.strip
        % The smaller example has a full-width feed and one end flush
        % with the board. The ground extends another W behind the feed.
        x = [-linspace(W / 2, B / 2, N / 2 + 1), linspace(W / 2, B / 2, N / 2 + 1)];
        y = linspace(-L / 2 - W, L / 2, 3 * N / 2 + 1);
        y(N / 2 + 1) = P.y;
    else
        x = unique([-linspace(W / 2, B / 2, N + 1), -linspace(w / 2, W / 2, N + 1), ...
                    linspace(w / 2, W / 2, N + 1), linspace(W / 2, B / 2, N + 1)]);
        y = unique([linspace(-B / 2, -L / 2, N + 1), linspace(-L / 2, P.y, N / 2 + 1), ...
                    linspace(P.y, L / 2, 3 * N / 2 + 1), linspace(L / 2, B / 2, N + 1)]);
    end
    x = sort(x);
    [X, Y, Z] = ndgrid(x, y, [0 h]);
    Nodes = [X(:) Y(:) Z(:)];
    A = reshape(1:numel(X), size(X));
    Faces = {A(:, :, 1), A(:, :, 2), squeeze(A(1, :, :)), squeeze(A(end, :, :)), ...
             squeeze(A(:, 1, :)), squeeze(A(:, end, :))};
    Tri = [];
    for f = 1:6
        F = Faces{f};
        a = F(1:end - 1, 1:end - 1);
        b = F(2:end, 1:end - 1);
        c = F(2:end, 2:end);
        d = F(1:end - 1, 2:end);
        Tri = [Tri; a(:) b(:) c(:); a(:) c(:) d(:)];
    end
    r1 = Nodes(Tri(:, 1), :);
    r2 = Nodes(Tri(:, 2), :);
    r3 = Nodes(Tri(:, 3), :);
    flip = sum(cross(r2 - r1, r3 - r1, 2) .* (r1 - [0 mean([y(1) y(end)]) h / 2]), 2) < 0;
    Tri(flip, [2 3]) = Tri(flip, [3 2]);
    rc = (r1 + r2 + r3) / 3;
    Patch = abs(rc(:, 3) - h) < 1e-12 & abs(rc(:, 1)) < W / 2 & abs(rc(:, 2)) < L / 2;
    if P.micro
        Line = abs(rc(:, 3) - h) < 1e-12 & abs(rc(:, 1)) < w / 2 & rc(:, 2) > P.y & rc(:, 2) < -L / 2;
        Patch = Patch | Line;
    end
    Metal = Patch | rc(:, 3) == 0;
    [RWG, Junction] = BuildListOfRWG(Nodes, Tri);
    assert(isempty(Junction) && size(RWG, 1) * 2 == size(Tri, 1) * 3);
    Mesh.Patch = find(Patch);
    Mesh.PEC = find(Metal(RWG(:, 5)) & Metal(RWG(:, 6)));
    Mesh.Diel = find(~Metal(RWG(:, 5)) & ~Metal(RWG(:, 6)));
    Mesh.nSurface = size(RWG, 1);

    % Keep the two original plate triangles connected at a feed junction.
    % One extra RWG per segment connects the port sheet to the plate.
    bottom = reshape(A(abs(x) <= w / 2, y == P.y, 1), 1, []);
    top = reshape(A(abs(x) <= w / 2, y == P.y, 2), 1, []);
    mid = size(Nodes, 1) + (1:2);
    Nodes = [Nodes; -w / 2 P.y h / 2; w / 2 P.y h / 2];
    Feed = [bottom mid(2); bottom(1) mid(2) mid(1); ...
            mid top(2); mid(1) top(2) top(1)];
    FeedTri = size(Tri, 1) + (1:4);
    Tri = [Tri; Feed];
    for j = 1:2
        if j == 1
            edge = bottom;
            t2 = FeedTri(1);
        else
            edge = top;
            t2 = FeedTri(4);
        end
        t1 = find(Metal & sum(ismember(Tri(1:numel(Metal), :), edge), 2) == 2, 1);
        RWG(end + 1, :) = [setdiff(Tri(t1, :), edge) edge(1) setdiff(Tri(t2, :), edge) edge(2) t1 t2];
    end
    for j = 1:3
        t1 = FeedTri(j);
        t2 = FeedTri(j + 1);
        edge = intersect(Tri(t1, :), Tri(t2, :));
        RWG(end + 1, :) = [setdiff(Tri(t1, :), edge) edge(1) setdiff(Tri(t2, :), edge) edge(2) t1 t2];
    end
    Mesh.Port = size(RWG, 1) - 1;
    Mesh.FeedTri = FeedTri;
    Geom.Nodes = Nodes;
    Mesh.tri = Tri;
    Mesh.RWG = RWG;
    Mesh.r1 = Nodes(Tri(:, 1), :);
    Mesh.r2 = Nodes(Tri(:, 2), :);
    Mesh.r3 = Nodes(Tri(:, 3), :);
    Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
    [Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);
    Mesh = GetRWGCommonEdgeLengths(Geom, Mesh);
    Mesh = GetCommonEdgeCenters(Geom, Mesh);
    if ~P.micro
        % Locate the full-width edge without relying on RWG ordering.
        Port = find(vecnorm(Mesh.rCommonEdge - [0 P.y h / 2], 2, 2) < 1e-12);
        assert(isscalar(Port) && abs(Mesh.l(Port) - w) < 1e-12);
        Mesh.V = zeros(size(RWG, 1), 1);
        Mesh.V(Port) = w;
        return
    end
    % Integrate a uniform 1 V/h impressed field on the rectangular port.
    % By reciprocity the same weights extract the mean current across it.
    Mesh.V = zeros(size(RWG, 1), 1);
    for side = 1:2
        t = RWG(:, side + 4);
        dz = Mesh.rc(t, 3) - Nodes(RWG(:, 2 * side - 1), 3);
        Mesh.V = Mesh.V + (3 - 2 * side) * Mesh.l .* dz .* ismember(t, FeedTri) / (2 * h);
    end
end

function S = SolvePatch(P, Geom, Mesh, f)
    % The first n rows test the interior. Share J on the exposed dielectric
    % and at PEC edges, but give each PEC face its own interior and exterior
    % trace. Only RWGs fully on the exposed dielectric carry M.
    ns = Mesh.nSurface;
    n = size(Mesh.RWG, 1);
    p = Mesh.PEC;
    d = Mesh.Diel;
    out = (1:ns).';
    out(p) = n + (1:numel(p));
    mag = n + numel(p) + (1:numel(d));
    Z = zeros(mag(end), 'like', 1j);
    Args = {Geom.Nodes.', uint32(Mesh.tri - 1).', Mesh.rc.', Mesh.Normal.', ...
            Mesh.A.', uint32(Mesh.RWG - 1).', Mesh.l.'};
    k0 = 2 * pi * f / P.c0;
    for region = 1:2
        if region == 1
            index = (1:n).';
            nr = sqrt(P.er * (1 - 1j * P.loss));
        else
            index = out;
            nr = 1;
        end
        eta = P.eta / nr;
        k = complex(k0 * nr);
        src = uint32((0:numel(index) - 1).');
        A = -fm_EJ_fn(Args{:}, src, src, k, complex(eta), P.plan);
        K = fm_HJ_fn(Args{:}, uint32(d - 1), src, k, P.plan);
        % Use electromagnetic duality and the reciprocal transpose.
        % M is scaled by eta0. The sign of the magnetic row is reversed.
        A = (A + A.') / 2;
        Z(index, index) = Z(index, index) + A;
        Z(index, mag) = Z(index, mag) + P.eta * K;
        Z(mag, index) = Z(mag, index) + P.eta * K.';
        Z(mag, mag) = Z(mag, mag) - (P.eta / eta)^2 * A(d, d);
    end
    V = zeros(size(Z, 1), 1);
    V(1:n) = Mesh.V;
    I = Z \ V;
    S.Zin = 1 / (V.' * I);
    S.Pin = 0.5 * real(1 / S.Zin);
    assert(S.Pin > 0, 'Nonpositive input power. Check the mesh.');
    S.Jout = I(out);
    S.Mout = zeros(ns, 1);
    S.Mout(d) = P.eta * I(mag);
    S.Jmetal = I(1:n);
    S.Jmetal(1:ns) = S.Jmetal(1:ns) - S.Jout;

    S.residual = norm(Z * I - V) / norm(V);
end

function [Gain, Efficiency, Prad] = Radiation(P, Geom, Mesh, S, f, Directions)
    % Integrate the linear RWG currents using three samples per triangle.
    k = 2 * pi * f / P.c0;
    ns = Mesh.nSurface;
    b = Mesh.RWG(1:ns, :);
    Moments = [P.eta * S.Jout S.Mout] .* Mesh.l(1:ns);
    % Gauss-Legendre in cos(theta), uniform azimuth for total power.
    n = 16;
    j = 1:n - 1;
    q = j ./ sqrt(4 * j.^2 - 1);
    [V, D] = eig(diag(q, 1) + diag(q, -1));
    [u, v] = ndgrid(diag(D), pi * (0:2 * n - 1) / n);
    r = sqrt(1 - u.^2);
    dir = [Directions; r(:) .* cos(v(:)) r(:) .* sin(v(:)) u(:)];
    T = zeros(size(dir, 1), 6);
    for side = 1:2
        t = b(:, 4 + side);
        Free = Geom.Nodes(b(:, 2 * side - 1), :);
        for m = 1:3
            Point = (Mesh.rc(t, :) + Geom.Nodes(Mesh.tri(t, m), :)) / 2;
            Basis = (3 - 2 * side) * (Point - Free) / 6;
            T = T + exp(1j * k * dir * Point.') * [Basis .* Moments(:, 1) Basis .* Moments(:, 2)];
        end
    end
    F = T(:, 1:3) - dir .* sum(dir .* T(:, 1:3), 2) - cross(dir, T(:, 4:6), 2);
    U = k^2 / (32 * pi^2 * P.eta) * sum(abs(F).^2, 2);
    Gain = 4 * pi * U(1:size(Directions, 1)) / S.Pin;
    Prad = pi / n * (2 * V(1, :).^2) * sum(reshape(U(size(Directions, 1) + 1:end), n, []), 2);
    Efficiency = Prad / S.Pin;
end

function ShowPatch(Geom, Mesh, Jmetal, f)
    mm = 1e3 * Geom.Nodes;
    figure('Color', 'w', 'Name', 'Patch and ground', 'Position', [60 100 1170 420]);
    tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile;
    hold on;
    for part = 1:3
        switch part
            case 1
                faces = setdiff(1:Mesh.FeedTri(1) - 1, [Mesh.Patch; find(Mesh.rc(:, 3) == 0)]);
                colour = [0.47 0.76 0.8];
                opacity = 0.22;
            case 2
                faces = [Mesh.Patch; find(Mesh.rc(:, 3) == 0)];
                colour = [0.94 0.64 0.23];
                opacity = 0.8;
            case 3
                faces = Mesh.FeedTri;
                colour = [0.8 0.16 0.1];
                opacity = 1;
        end
        patch('Vertices', mm, 'Faces', Mesh.tri(faces, :), 'FaceColor', colour, ...
              'FaceAlpha', opacity, 'EdgeColor', [0.1 0.18 0.23], 'EdgeAlpha', 0.25);
    end
    axis tight;
    view(32, 28);
    pbaspect([1 1 0.32]);
    xlabel('x [mm]');
    ylabel('y [mm]');
    zlabel('z [mm]');
    title('Mesh (height exaggerated)');

    names = {'Patch', 'Ground'};
    for part = 1:2
        nexttile;
        if part == 1
            faces = Mesh.Patch;
        else
            faces = find(Mesh.rc(:, 3) == 0);
        end
        patch('Faces', Mesh.tri(faces, :), 'Vertices', mm, 'EdgeColor', 'none', ...
              'FaceVertexCData', vecnorm(Jmetal(faces, :), 2, 2), 'FaceColor', 'flat');
        axis equal tight;
        view(2);
        colorbar;
        xlabel('x [mm]');
        ylabel('y [mm]');
        title([names{part} '  |J_s| [A/m]']);
    end
    sgtitle(sprintf('Surface currents at %.3f GHz, 1 V peak', f / 1e9));
end
