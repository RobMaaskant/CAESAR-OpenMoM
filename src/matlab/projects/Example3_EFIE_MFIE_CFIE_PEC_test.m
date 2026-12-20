%% Example 3 - EFIE, MFIE and CFIE scattering from a closed PEC box
% A 1 V/m x-polarized plane wave propagates along -z with exp(+jwt).
% Run CompileAll once to build the CAESAR MEX functions.

src = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(src, 'matlab', 'functions')), fullfile(src, 'c', 'mex'));

%% Free-space parameters and box dimensions
Const      = LoadConstants;
Const.Freq = 1e9;
Lambda     = Const.c0 / Const.Freq;
k          = 2*pi / Lambda;
eta        = Const.Eta0;

L        = 0.2 * Lambda;   % Depth, from z = 0 to z = -L
Wx       = 0.7 * Lambda;
Wy       = 0.7 * Lambda;
CellSize = Lambda / 20;
alpha    = 0.5;            % EFIE weight in the CFIE

%% Closed surface mesh and RWGs
Geom = struct();
Mesh = struct();
[Geom.Nodes, Mesh.tri] = BoxMesh(Wx, Wy, L, CellSize);
Mesh.r1 = Geom.Nodes(Mesh.tri(:, 1), :);
Mesh.r2 = Geom.Nodes(Mesh.tri(:, 2), :);
Mesh.r3 = Geom.Nodes(Mesh.tri(:, 3), :);
Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
[Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);

[Mesh.RWG, JunctionRWGs] = BuildListOfRWG(Geom.Nodes, Mesh.tri);
Mesh = GetRWGCommonEdgeLengths(Geom, Mesh);
Mesh = GetCommonEdgeCenters(Geom, Mesh);
NoOfRWGs = size(Mesh.RWG, 1);
assert(isempty(JunctionRWGs) && 2*NoOfRWGs == 3*size(Mesh.tri, 1), ...
       'Every edge of the closed box must support exactly one RWG.');

% No ports are needed for plane-wave illumination.
Geom.Polygons                = [];
Geom.ResolutionBoundaryNodes = [];
Geom.Ports.VoltageGap.Pos    = [];
Mesh.CellSize                = CellSize;
Mesh.TriFromPolygonNo        = zeros(size(Mesh.tri, 1), 1);
Mesh.Ports.VoltageGap.RWGPortIndex = [];

fprintf('%d nodes, %d triangles, %d RWGs\n', ...
        size(Geom.Nodes, 1), size(Mesh.tri, 1), NoOfRWGs);
figure('Name', 'PEC box', 'Color', 'w');
patch('Faces', Mesh.tri, 'Vertices', Geom.Nodes/Lambda, ...
      'FaceColor', [0.58 0.81 0.94], 'EdgeColor', [0.12 0.25 0.36], ...
      'LineWidth', 0.6, 'FaceLighting', 'flat');
BoxView();
camlight headlight
title(sprintf('PEC box (%d triangles)', size(Mesh.tri, 1)));
drawnow

%% MEX input arrays
% The C routines use zero-based indices and one entity per column.
Nodes   = Geom.Nodes.';
Tris    = uint32(Mesh.tri - 1).';
Tri_rc  = Mesh.rc.';
Normals = Mesh.Normal.';
Areas   = Mesh.A.';
RWGs    = uint32(Mesh.RWG - 1).';
RWG_l   = Mesh.l.';
Indices = uint32(0:NoOfRWGs-1).';
Args    = {Nodes, Tris, Tri_rc, Normals, Areas, RWGs, RWG_l, Indices, Indices};

% Distance limit, test and source quadrature orders, singular terms.
h = max(Mesh.l);
Const.IntegPlanEFIE = [1.1*h,  64, 7, 3;
                       2.5*h,   7, 7, 0;
                         Inf,   3, 3, 0];
Const.IntegPlanMFIE = Const.IntegPlanEFIE;

%% Incident plane wave
% Test E_inc with f_m and H_inc with n x f_m.
[V_EFIE, V_MFIE] = TestPlaneWave(Geom, Mesh, k, eta);

%% EFIE
% The minus sign puts the electric equation in the passive impedance
% convention. Use the same convention when combining it with the MFIE.
fprintf('Solving the EFIE ...\n');
Z_EFIE = -fm_EJ_fn(Args{:}, complex(k), complex(eta), Const.IntegPlanEFIE);
I_EFIE = Z_EFIE \ V_EFIE;

%% MFIE
% n_fm_HJ_fn returns the principal value. For outward normals, add
% half the RWG Gram matrix to account for the field discontinuity.
fprintf('Solving the MFIE ...\n');
Z_fm_fn = fm_fn(Nodes, Normals, Areas, RWGs, RWG_l, Indices, Indices);
Z_MFIE  = n_fm_HJ_fn(Args{:}, complex(k), Const.IntegPlanMFIE) + 0.5*Z_fm_fn;
I_MFIE  = Z_MFIE \ V_MFIE;

%% CFIE
% Scale both sides of the magnetic equation to electric-field units.
fprintf('Solving the CFIE ...\n');
Z_CFIE = alpha*Z_EFIE + (1-alpha)*eta*Z_MFIE;
V_CFIE = alpha*V_EFIE + (1-alpha)*eta*V_MFIE;
I_CFIE = Z_CFIE \ V_CFIE;

%% Compare the currents on a common scale
I = [I_EFIE I_MFIE I_CFIE];
Names = {'EFIE', 'MFIE', 'CFIE'};
J = zeros(size(Mesh.tri, 1), 3, 3);
for m = 1:3
    [Jactive, TriIndices] = GetCurCentroids(Geom, Mesh, I(:, m), 1:NoOfRWGs);
    J(TriIndices, :, m) = Jactive;
end
Current = 20*log10(max(squeeze(vecnorm(J, 2, 2)), realmin));
Peak = ceil(max(Current(:)));

figure('Name', 'Surface currents', 'Color', 'w', 'Position', [60 100 1250 455]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for m = 1:3
    nexttile
    patch('Faces', Mesh.tri, 'Vertices', Geom.Nodes/Lambda, ...
          'FaceVertexCData', Current(:, m), 'FaceColor', 'flat', 'EdgeColor', 'none');
    BoxView();
    set(gca, 'CLim', [Peak-30 Peak]);
    title(Names{m});
end
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = '|J_s| [dB re 1 A/m]';
sgtitle('Induced surface current on the PEC box');

%% Check the total electric field inside the conductor
% The incident and scattered fields should cancel at interior points.
% Report the RMS magnitude relative to the 1 V/m incident wave.
[x, y] = ndgrid((-2:2)*Wx/6, (-2:2)*Wy/6);
Points = [x(:) y(:) -L/2*ones(numel(x), 1)];
Einc = [exp(1j*k*Points(:, 3)) zeros(size(Points, 1), 2)];
Const.IntegPlanEFIE = [2*h, 1, 7, 3; Inf, 1, 7, 0];
InteriorError = zeros(1, 3);
for m = 1:3
    Field = NearField_MoMEngine(Const, Geom, Mesh, 1:NoOfRWGs, I(:, m), ...
                               'J', Points, 'E', 1, k);
    InteriorError(m) = norm(Einc + Field.E, 'fro') / norm(Einc, 'fro');
    fprintf('%s interior RMS field = %.3f%% of incident field\n', ...
            Names{m}, 100*InteriorError(m));
end

%% Local functions
function [Nodes, Tri] = BoxMesh(Wx, Wy, L, CellSize)
% Use a shared Cartesian grid so adjacent faces have identical edge nodes.
    validateattributes(CellSize, {'numeric'}, {'real', 'finite', 'positive', 'scalar'});
    N = max(1, round([Wx Wy L] / CellSize));
    [x, y, z] = ndgrid(linspace(-Wx/2, Wx/2, N(1)+1), ...
                       linspace(-Wy/2, Wy/2, N(2)+1), linspace(-L, 0, N(3)+1));
    Index = reshape(1:numel(x), size(x));
    Faces = {Index(:, :, end), Index(:, :, 1), ...
             squeeze(Index(1, :, :)), squeeze(Index(end, :, :)), ...
             squeeze(Index(:, 1, :)), squeeze(Index(:, end, :))};

    Tri = cell(6, 1);
    for f = 1:6
        Face = Faces{f};
        a = Face(1:end-1, 1:end-1);
        b = Face(2:end,   1:end-1);
        c = Face(2:end,   2:end);
        d = Face(1:end-1, 2:end);
        % Alternate diagonals to avoid favouring one direction.
        [i, j] = ndgrid(1:size(a, 1), 1:size(a, 2));
        a = a(:); b = b(:); c = c(:); d = d(:);
        p = mod(i(:)+j(:), 2) == 0;
        Tri{f} = [a(p)  b(p)  c(p);  a(p)  c(p)  d(p);
                  a(~p) b(~p) d(~p); b(~p) c(~p) d(~p)];
    end

    % Retain only surface nodes and orient the triangles outwards.
    Tri = vertcat(Tri{:});
    [Used, ~, Map] = unique(Tri(:));
    Nodes = [x(Used) y(Used) z(Used)];
    Tri = reshape(Map, size(Tri));
    A = Nodes(Tri(:, 1), :);
    B = Nodes(Tri(:, 2), :);
    C = Nodes(Tri(:, 3), :);
    Centre = [0 0 -L/2];
    Flip = sum(cross(B-A, C-A, 2).*(A-Centre), 2) < 0;
    Tri(Flip, [2 3]) = Tri(Flip, [3 2]);
end

function [V_EFIE, V_MFIE] = TestPlaneWave(Geom, Mesh, k, eta)
% Three-point quadrature on each half RWG. The triangle area cancels
% the 1/(2A) basis normalization, leaving a signed edge length over six.
    V_EFIE = zeros(size(Mesh.RWG, 1), 1);
    V_MFIE = zeros(size(Mesh.RWG, 1), 1);
    for side = 1:2
        t = Mesh.RWG(:, 4+side);
        Free = Geom.Nodes(Mesh.RWG(:, 2*side-1), :);
        for m = 1:3
            Point = (Mesh.rc(t, :) + Geom.Nodes(Mesh.tri(t, m), :)) / 2;
            Rho = Point - Free;
            nRho = cross(Mesh.Normal(t, :), Rho, 2);
            Weight = (3-2*side)*Mesh.l.*exp(1j*k*Point(:, 3))/6;
            % Ex = exp(j*k*z), Hy = -Ex/eta. The magnetic RHS is
            % -<n x f_m, H_inc>, hence the positive sign below.
            V_EFIE = V_EFIE + Weight.*Rho(:, 1);
            V_MFIE = V_MFIE + Weight.*nRho(:, 2)/eta;
        end
    end
end

function BoxView()
    axis equal tight
    view(35, 28)
    xlabel('x / \lambda'); ylabel('y / \lambda'); zlabel('z / \lambda');
end

