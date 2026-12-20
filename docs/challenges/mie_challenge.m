function d=mie_challenge(root,out)
% Off-axis PMCHWT field scan. Mesh, assembly and Mie functions adapted
% from CAESAR OpenMoM Example 2. Use absolute paths.
old=path; guard=onCleanup(@()path(old));
addpath(genpath(fullfile(root,'src','matlab','functions')),fullfile(root,'src','c','mex'))
if ~isfolder(out),mkdir(out);end
d.matlab=version;d.platform=computer;
cc=mex.getCompilerConfigurations('C','Selected'); d.compiler=cc.Name;
for n=[4 6 8]
    [r,s]=scan(n); disp(r)
    if n==4,d.mesh=r;else,d.mesh(end+1)=r;end
end
d.data=s;
fid=fopen(fullfile(out,'mie.json'),'wt');fprintf(fid,'%s',jsonencode(d));fclose(fid);
end

function [r,s]=scan(Divisions)
%% Free space and sphere parameters
Const       = LoadConstants;
Const.Freq  = 1e9;
Lambda      = Const.c0 / Const.Freq;
R           = 0.45*Lambda;
epsr_sphere = 3.2;            % Nonmagnetic dielectric in free space


k0   = 2*pi / Lambda;
eta0 = Const.Eta0;
k1   = k0 * sqrt(epsr_sphere);
eta1 = eta0 / sqrt(epsr_sphere);

% The dense system has 60*Divisions^2 unknowns. Doubling Divisions
% increases matrix storage by a factor of 16.

%% Triangular surface mesh and RWGs
Geom = struct();
Mesh = struct();
[Geom.Nodes, Mesh.tri] = SphereMesh(R, Divisions);

Mesh.r1 = Geom.Nodes(Mesh.tri(:, 1), :);
Mesh.r2 = Geom.Nodes(Mesh.tri(:, 2), :);
Mesh.r3 = Geom.Nodes(Mesh.tri(:, 3), :);
Mesh.rc = (Mesh.r1 + Mesh.r2 + Mesh.r3) / 3;
[Mesh.A, Mesh.Normal] = AreaNormalTriangle(Mesh.r1, Mesh.r2, Mesh.r3);

[Mesh.RWG, JunctionRWGs] = BuildListOfRWG(Geom.Nodes, Mesh.tri);
Mesh = GetRWGCommonEdgeLengths(Geom, Mesh);
Mesh = GetCommonEdgeCenters(Geom, Mesh);
NoOfRWGs = size(Mesh.RWG, 1);
assert(isempty(JunctionRWGs) && NoOfRWGs == 30*Divisions^2, ...
       'Every edge of the closed sphere must support one RWG.');

% No ports are needed for plane-wave illumination.
Geom.Polygons                = [];
Geom.ResolutionBoundaryNodes = [];
Geom.Ports.VoltageGap.Pos    = [];
Mesh.CellSize                = [];
Mesh.TriFromPolygonNo        = zeros(size(Mesh.tri, 1), 1);
Mesh.Ports.VoltageGap.RWGPortIndex = [];

fprintf('%d nodes, %d triangles, %d RWGs, %d unknowns\n', ...
        size(Geom.Nodes, 1), size(Mesh.tri, 1), NoOfRWGs, 2*NoOfRWGs);
fprintf('Mean edge length = lambda / %.2f\n', Lambda / mean(Mesh.l));

%% PMCHWT matrix (medium 1 inside, medium 2 outside)
% The MEX routines use zero-based indices and one entity per column.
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
Const.IntegPlanEFIE = [0.9*h,  7, 7, 3;
                       2.5*h,  7, 7, 0;
                         Inf,  3, 3, 0];
Const.IntegPlanMFIE = Const.IntegPlanEFIE;

% Duality in each medium gives EM = -HJ and HM = EJ / eta^2.
% Scale the unknowns as [eta0*Js; j*Ms] (Chang and Harrington).
fprintf('Assembling the exterior and interior reactions ...\n');
Z_EJ_2 = fm_EJ_fn(Args{:}, complex(k0), complex(eta0), Const.IntegPlanEFIE);
Z_EJ_1 = fm_EJ_fn(Args{:}, complex(k1), complex(eta1), Const.IntegPlanEFIE);
Z_HJ   = fm_HJ_fn(Args{:}, complex(k0), Const.IntegPlanMFIE) ...
       + fm_HJ_fn(Args{:}, complex(k1), Const.IntegPlanMFIE);

Z = [(Z_EJ_2 + Z_EJ_1)/eta0,  1j*Z_HJ;
     1j*Z_HJ,                 eta0*(Z_EJ_2/eta0^2 + Z_EJ_1/eta1^2)];
clear Z_EJ_1 Z_EJ_2 Z_HJ

%% Test the incident plane wave and solve for both currents
% Ex = exp(j*k0*z) V/m and Hy = -Ex/eta0 A/m.
V_E = TestPlaneWave(Geom, Mesh, k0, 1);
V_H = -TestPlaneWave(Geom, Mesh, k0, 2) / eta0;

fprintf('Solving the PMCHWT system ...\n');
I  = Z \ -[V_E; 1j*eta0*V_H];
Js = I(1:NoOfRWGs) / eta0;
Ms = -1j * I(NoOfRWGs+1:end);

r.n=Divisions;r.unknowns=numel(I);
r.residual=norm(Z*I+[V_E;1j*eta0*V_H])/norm([V_E;1j*eta0*V_H]);
clear Z
z=(-160:160)'/100;
P=[0.15*ones(size(z)) zeros(size(z)) z];
keep=abs(vecnorm(P,2,2)-.45)>.04; P=P(keep,:)*Lambda;
Inside=vecnorm(P,2,2)<R; Outside=~Inside;
E=zeros(size(P)); H=E;
Const.IntegPlanEFIE=[1.5*h 1 7 3; Inf 1 7 0];
Const.IntegPlanMFIE=Const.IntegPlanEFIE;
[E(Inside,:),H(Inside,:)]=CurrentFields(Const,Geom,Mesh,-Js,-Ms,P(Inside,:),k1,eta1);
[E(Outside,:),H(Outside,:)]=CurrentFields(Const,Geom,Mesh,Js,Ms,P(Outside,:),k0,eta0);
inc=exp(1j*k0*P(Outside,3));
E(Outside,1)=E(Outside,1)+inc; H(Outside,2)=H(Outside,2)-inc/eta0;
[A,B]=MieFields(P,R,k0,eta0,k1,eta1);
rel=@(x,y) norm(x-y,'fro')/norm(y,'fro');
r.E=rel(E,A);r.H=rel(H,B);
r.interior=rel(E(Inside,:),A(Inside,:));r.exterior=rel(E(Outside,:),A(Outside,:));
s.z=z(keep);s.inside=Inside;s.Ex=[E(:,1) A(:,1)];s.Ez=[E(:,3) A(:,3)];s.Hy=[H(:,2) B(:,2)];
for name={'Ex','Ez','Hy'}
 f=name{1}; a=s.(f);s.(f)=[abs(a) real(a) imag(a)];
end
assert(all(isfinite([A B H E]),'all') && r.residual<1e-8)
end

function [Nodes, Tri] = SphereMesh(R, Divisions)
% Subdivide the 20 equilateral faces of a regular icosahedron. Project
% the new vertices onto the sphere and merge copies on shared edges.
    validateattributes(R, {'numeric'}, {'real', 'finite', 'scalar', 'positive'});
    validateattributes(Divisions, {'numeric'}, {'scalar', 'integer', 'positive'});

    g = (1 + sqrt(5)) / 2;
    V = [0  1  g; 0  1 -g; 0 -1  g; 0 -1 -g];
    V = [V; V(:, [2 3 1]); V(:, [3 1 2])];
    Faces = convhull(V);
    n = Divisions;
    [i, j] = find(tril(true(n+1)));
    Weights = [n+1-i, i-j, j-1];
    Index = zeros(n+1);
    Index(tril(true(n+1))) = 1:numel(i);

    % The same triangular grid is reused on every face.
    Grid = zeros(n^2, 3);
    for row = 1:n
        a = Index(row, 1:row);
        b = Index(row+1, 1:row+1);
        Grid((row-1)^2+(1:row), :) = [a; b(1:end-1); b(2:end)].';
        Grid(row^2-row+2:row^2, :) = [a(1:end-1); b(2:end-1); a(2:end)].';
    end

    N = size(Weights, 1);
    Nodes = zeros(20*N, 3);
    Tri   = zeros(20*n^2, 3);
    for f = 1:20
        Nodes((f-1)*N+(1:N), :) = Weights * V(Faces(f, :), :) / n;
        Tri((f-1)*n^2+(1:n^2), :) = Grid + (f-1)*N;
    end
    [~, First, Map] = unique(round(Nodes, 12), 'rows');
    Nodes = R * Nodes(First, :) ./ vecnorm(Nodes(First, :), 2, 2);
    Tri = Map(Tri);

    % Orient every normal outwards, independent of the hull winding.
    A = Nodes(Tri(:, 1), :);
    B = Nodes(Tri(:, 2), :);
    C = Nodes(Tri(:, 3), :);
    Flip = sum(cross(B-A, C-A, 2).*A, 2) < 0;
    Tri(Flip, [2 3]) = Tri(Flip, [3 2]);
end

function V = TestPlaneWave(Geom, Mesh, k, Component)
% Integrate the linear RWG and plane-wave phase at three points per face.
    V = zeros(size(Mesh.RWG, 1), 1);
    for side = 1:2
        t = Mesh.RWG(:, 4+side);
        Free = Geom.Nodes(Mesh.RWG(:, 2*side-1), Component);
        for m = 1:3
            Point = (Mesh.rc(t, :) + Geom.Nodes(Mesh.tri(t, m), :)) / 2;
            V = V + (3-2*side)*Mesh.l.*(Point(:, Component)-Free).*exp(1j*k*Point(:, 3))/6;
        end
    end
end

function [E, H] = CurrentFields(Const, Geom, Mesh, Js, Ms, probes, k, eta)
% Use electric-current reactions for both sources by electromagnetic duality.
% Limit each block of observation points to keep the MEX matrices small.
    Const.Eta0 = eta;
    RWGs = 1:numel(Js);
    E = zeros(size(probes,1), 3);
    H = zeros(size(probes,1), 3);
    for first = 1:64:size(probes,1)
        ix = first:min(first+63, size(probes,1));
        Points = probes(ix,:);
        FJ = NearField_MoMEngine(Const, Geom, Mesh, RWGs, Js, 'J', Points, 'EH', 1, k);
        FM = NearField_MoMEngine(Const, Geom, Mesh, RWGs, Ms, 'J', Points, 'EH', 1, k);
        E(ix, :) = FJ.E - FM.H;
        H(ix, :) = FJ.H + FM.E/eta^2;
    end
end

function [E, H] = MieFields(Points, R, k0, eta0, k1, eta1)
% Mie series for an x-polarized wave travelling along -z.
% Work in the right-handed frame (x,-y,-z), then rotate the fields back.
% For exp(+jwt) the outgoing waves use spherical Hankel functions of kind 2.
    r = vecnorm(Points, 2, 2);
    phi = atan2(-Points(:, 2), Points(:, 1));
    mu = -Points(:, 3) ./ max(r, realmin);
    mu(r == 0) = 1;
    st = sqrt(max(0, 1-mu.^2));
    cp = cos(phi);
    sp = sin(phi);
    er = [st.*cp, -st.*sp, -mu];
    et = [mu.*cp, -mu.*sp,  st];
    ep = [-sp,    -cp,      zeros(size(r))];

    x = k0*R;
    y = k1*R;
    Inside = r < R*(1-1e-12);
    Outside = ~Inside;
    E = zeros(size(Points));
    H = zeros(size(Points));
    PiPrev = zeros(size(r));
    PiN = ones(size(r));
    Nmax = ceil(x + 4*x^(1/3) + 8);

    for n = 1:Nmax
        % Match tangential E and H at the interface, separately for TE
        % and TM waves. The two unknowns are scattered and internal weights.
        [j0, d0] = RadialWave(n, x, false);
        [h0, dh] = RadialWave(n, x, true);
        [j1, d1] = RadialWave(n, y, false);
        % Ratios of determinants avoid ill-scaled linear systems at high n.
        u = eta0/eta1;
        TE = [u*j0*d1 - d0*j1; j0*dh - d0*h0] / (dh*j1 - u*h0*d1);
        TM = [u*d0*j1 - j0*d1; d0*h0 - j0*dh] / (h0*d1 - u*dh*j1);

        % Evaluate each radial function only in its physical region.
        [ji, di, qi] = RadialWave(n, k1*r(Inside), false);
        [ho, dho, qho] = RadialWave(n, k0*r(Outside), true);
        % Columns 1:3 contain f, d and q for TE. Columns 4:6 are for TM.
        a = zeros(numel(r), 6);
        a(Inside, :)  = [TE(2)*[ji di qi], TM(2)*[ji di qi]];
        a(Outside, :) = [TE(1)*[ho dho qho], TM(1)*[ho dho qho]];

        % Angular recurrence has finite limits at both poles.
        Tau = n*mu.*PiN - (n+1)*PiPrev;
        P = n*(n+1)*st.*PiN;
        c = (-1j)^n * (2*n+1)/(n*(n+1));
        E = E + c*(1j*P.*cp.*a(:, 6).*er ...
            + cp.*(PiN.*a(:, 1) + 1j*Tau.*a(:, 5)).*et ...
            - sp.*(Tau.*a(:, 1) + 1j*PiN.*a(:, 5)).*ep);
        H = H + c*(1j*P.*sp.*a(:, 3).*er ...
            + sp.*(PiN.*a(:, 4) + 1j*Tau.*a(:, 2)).*et ...
            + cp.*(Tau.*a(:, 4) + 1j*PiN.*a(:, 2)).*ep);
        PiNext = ((2*n+1)*mu.*PiN - (n+1)*PiPrev)/n;
        PiPrev = PiN;
        PiN = PiNext;
    end
    % Add the exact plane wave outside. Expanding it out to 5 wavelengths
    % would require many more terms than the scattered field.
    Incident = exp(1j*k0*Points(Outside, 3));
    E(Outside, 1) = E(Outside, 1) + Incident;
    H(Outside, 2) = H(Outside, 2) - Incident;
    H(Inside, :)  = H(Inside, :) / eta1;
    H(Outside, :) = H(Outside, :) / eta0;
end

function [f, d, q] = RadialWave(n, x, Outgoing)
% Return f_n(x), (x*f_n(x))'/x and f_n(x)/x, including the origin limit.
    AtCentre = x == 0;
    x(AtCentre) = 1;
    scale = sqrt(pi./(2*x));
    if Outgoing
        f = scale .* besselh(n+0.5, 2, x);
        previous = scale .* besselh(n-0.5, 2, x);
    else
        f = scale .* besselj(n+0.5, x);
        previous = scale .* besselj(n-0.5, x);
    end
    q = f ./ x;
    d = previous - n*q;
    f(AtCentre) = 0;
    q(AtCentre) = (n == 1)/3;
    d(AtCentre) = 2*q(AtCentre);
end

