%% Example 1 - Half-wave strip dipole in free space
% Run from this folder after compiling the MEX functions with CompileAll.
% All dimensions are in metres. Voltages and currents are peak phasors.

src = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(src, 'matlab', 'functions')), fullfile(src, 'c', 'mex'));

%% Frequency and free-space constants
Const      = LoadConstants;
Const.Freq = 1e9;
Lambda     = Const.c0 / Const.Freq;
k          = 2 * pi / Lambda;

%% Strip geometry
% Columns are x, y, z and polygon number. The small centre square
% supports one diagonal RWG for the delta-gap excitation.
L             = Lambda / 2;   % Length dipole strip
W             = Lambda / 100; % Width dipole strip
Geom          = struct();
Mesh          = struct();
Geom.Polygons = [-L / 2 -W / 2 0 1
                 -L / 2 +W / 2 0 1
                 -W / 2 +W / 2 0 1
                 -W / 2 -W / 2 0 1
                 -W / 2 -W / 2 0 2  % port polygon
                 -W / 2 +W / 2 0 2
                 +W / 2 +W / 2 0 2
                 +W / 2 -W / 2 0 2
                 +W / 2 +W / 2 0 3
                 +W / 2 -W / 2 0 3
                 +L / 2 -W / 2 0 3
                 +L / 2 +W / 2 0 3];

Geom.ResolutionBoundaryNodes = L / 10; % Boundary nodes, spacing [m]
Mesh.CellSize = 100; % Larger than the strip to omit interior nodes

%% Mesh the strip and locate the feed
Geom.Ports.VoltageGap.Pos = [0 0 0]; % List of port positions

[Mesh, Geom, BN]    = MeshGeometry(Mesh, Geom, Const);
[RWG, JunctionRWGs] = BuildListOfRWG(Geom.Nodes, Mesh.tri);
Mesh.RWG            = [RWG; JunctionRWGs];
Mesh                = GetRWGCommonEdgeLengths(Geom, Mesh);
Mesh                = GetCommonEdgeCenters(Geom, Mesh);
[Mesh, Geom]        = DefinePortPolarityUniquely(Mesh, Geom);

%% Show the triangulated structure
figure;
ShowMeshedGeometry(Const, Geom, Mesh);

%% Integration rules and MEX input arrays
% Each row gives the distance limit, test and source quadrature
% orders, and the number of singular terms to subtract.
Const.IntegPlanEFIE = [0.01 * Lambda, 7, 7, 3
                       0.30 * Lambda, 7, 7, 2
                       0.40 * Lambda, 3, 3, 1
                                 Inf, 3, 7, 0];
Const.IntegPlanMFIE = Const.IntegPlanEFIE;

% The C routines expect one entity per column and zero-based indices.
Nodes           = Geom.Nodes.';
Tris            = uint32(Mesh.tri - 1).';
Tri_rc          = Mesh.rc.';
Areas           = Mesh.A.';
RWGs            = uint32(Mesh.RWG - 1).';
RWG_l           = Mesh.l.';
k               = complex(k);
eta             = complex(Const.Eta0);
IntegrationPlan = Const.IntegPlanEFIE;
Normals         = Mesh.Normal.';

%% Build MoM matrix
SourceRWGs       = 1:size(Mesh.RWG, 1);
ObservationRWGs  = SourceRWGs;
SourceRWGsC      = uint32(SourceRWGs - 1).';
ObservationRWGsC = uint32(ObservationRWGs - 1).';
Z                = -fm_EJ_fn (Nodes, Tris, Tri_rc, Normals, Areas, RWGs, RWG_l, ...
                              SourceRWGsC, ObservationRWGsC, k, eta, IntegrationPlan);

%% Excite the feed with a 1 V delta gap
Vin             = 1;
V               = zeros(size(Z, 1), 1);
RWGPortIndex    = Mesh.Ports.VoltageGap.RWGPortIndex;
V(RWGPortIndex) = Mesh.l(RWGPortIndex) * Vin;

%% Solve for current
I = Z \ V;

%% Show electric current
RWGIndices = 1:length(I);
% GetCurCentroids returns only triangles carrying nonzero current.
[Jactive, TriIndices] = GetCurCentroids(Geom, Mesh, I, RWGIndices);
J                     = zeros(size(Mesh.rc));
J(TriIndices, :)      = Jactive;
PlotAverageSurfaceCurrent(Geom, Mesh, J, 'EFIE surface current |J| [dB re 1 A/m]');

%% 1. Input impedance
TotCurrent = Mesh.l(RWGPortIndex) * I(RWGPortIndex); % Feed current [A]
Zant       = Vin / TotCurrent;
fprintf('Input impedance = %.4f %+.4fj ohm\n', real(Zant), imag(Zant));

%% 2. Gain in the xy plane
Phi          = (0:1:360) / 180 * pi;
r            = 100 * Lambda;
X            = r * cos(Phi);
Y            = r * sin(Phi);
rObserv      = [X(:) Y(:) zeros(numel(X), 1)];
FieldTypeOut = 'E';
SourceTypeIn = 'J';
Field           = NearField_MoMEngine(Const, Geom, Mesh, RWGIndices, I, SourceTypeIn, ...
                                  rObserv, FieldTypeOut, 1, k);
E    = Field.E;
G    = E * r * exp(1j * k * r); % Far field function
U    = sum(abs(G).^2, 2) / (2 * real(eta));
Pin  = 1 / 2 * real(Zant) * abs(TotCurrent)^2;
Uiso = Pin / (4 * pi);
Gain = 10 * log10(U / Uiso);
figure;
plot(Phi * 180 / pi, Gain);
grid on;
xlabel('\phi [deg]');
ylabel('Gain [dBi]');
[MaxGain, Index] = max(Gain);
fprintf('Peak gain in the xy plane = %.4f dBi at %.0f deg\n', MaxGain, Phi(Index) * 180 / pi);

%% 3. Received power by reciprocity
% A plane wave arrives from the direction of peak gain in the xy plane.
% Use the transmit pattern without complex conjugation for reciprocity.
Eo    = [1 0 0]; % Incident electric field [V/m], x-polarized
Var   = -2 * 1j * Lambda / (eta * TotCurrent) * (G(Index, :) * Eo.'); % Open-circuit voltage
Zload = conj(Zant); % Conjugate match at the operating frequency
Iload = Var / (Zant + Zload);
Pload = 0.5 * real(Zload) * abs(Iload)^2;
fprintf('Power delivered to the load = %.6f uW\n', Pload * 1e6);
