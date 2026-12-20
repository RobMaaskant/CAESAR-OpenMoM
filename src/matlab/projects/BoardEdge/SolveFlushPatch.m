function Result = SolveFlushPatch(freq,portLevel)
% Solve the finite-board patch for a unit peak gap voltage.
% Input frequency is in GHz. Return currents and cuts at 4.815 GHz.
if nargin < 1, freq = 4.815; end
if nargin < 2, portLevel = 3; end
N = 4;
projects = fileparts(fileparts(mfilename('fullpath')));
src = fileparts(fileparts(projects));
addpath(genpath(fullfile(src,'matlab','functions')),fullfile(src,'c','mex'));
P = LoadConstants;
P.eta = P.Eta0;
P.W = 24e-3;
P.L = 19.3e-3;
P.h = 1.575e-3;
P.B = 46e-3;
P.er = 2.2;
P.loss = 0.0009;
P.w = 1.6e-3;
P.y = -P.B/2;


P.level = 2;
P.port = portLevel;
[Geom,Mesh] = PatchMesh(P,N);
a = max(Mesh.l);
P.plan = [0.85*a, 64, 7, 3; 1.8*a, 7, 7, 2; Inf, 3, 3, 0];
n = Mesh.nSurface;
p = Mesh.PEC;
d = Mesh.Diel;
out = (1:n).';
out(p) = n+(1:numel(p));
mag = n+numel(p)+(1:numel(d));
v = zeros(mag(end),1);
v(1:numel(Mesh.V)) = Mesh.V;
Result.GHz = freq(:);
for j = 1:numel(freq)
    f = freq(j)*1e9;
    [Z,b,Y0] = SolvePatch(P,Geom,Mesh,f);
    rhs = b+v/2;
    x = Z\rhs;
    Y = Y0+rhs.'*x;
    Result.Zin(j,1) = 1/Y;
    Result.Zjump(j,1) = 1/(v.'*x);
    Result.residual(j,1) = norm(Z*x-rhs)/norm(rhs);
    fprintf('%.3f GHz, %d unknowns, Zin = %.4f %+.4fj ohm\n',...
        freq(j),numel(x),real(1/Y),imag(1/Y))
    clear Z
    if abs(freq(j)-4.815)>1e-8, continue; end

    % Air-side equivalent currents include the prescribed magnetic lift.
    S.Jout = x(out);
    S.Mout = Mesh.M;
    S.Mout(d) = S.Mout(d)+P.eta*x(mag);
    S.Pin = real(Y)/2;
    Jmetal = S.Jout-x(1:n);
    [J,active] = GetCurCentroids(Geom,Mesh,Jmetal,1:n);
    sheet = zeros(size(Mesh.rc));
    sheet(active,:) = J;
    Result.sheet = sheet(Mesh.Patch,:);
    Result.nodes = Geom.Nodes;
    Result.faces = Mesh.tri(Mesh.Patch,:);
    Result.Pin = S.Pin;
    Result.Jmetal = Jmetal;
    Result.RWG = Mesh.RWG;
    Result.tri = Mesh.tri;
    Result.patch = Mesh.Patch;
    Result.ell = Mesh.l;
    Result.A = Mesh.A;

    % Signed theta in the xz and yz planes. Broadside points along +z.
    theta = (-180:180).';
    r = sind(theta); w = cosd(theta); t = zeros(size(r));
    dirs = [r t w; t r w];
    [gain,Result.eff,Result.Prad] = Radiation(P,Geom,Mesh,S,f,dirs);
    Result.theta = theta;
    Result.gain = 10*log10(reshape(gain,[],2));
    fprintf('Broadside %.3f dBi, Prad / Pin = %.5f\n',Result.gain(181,1),Result.eff)
end
end

function [Z,b,Y0] = SolvePatch(P,Geom,Mesh,f)
    ns = Mesh.nSurface;
    n = size(Mesh.RWG,1);
    p = Mesh.PEC; d = Mesh.Diel;
    out = (1:ns).';
    out(p) = n+(1:numel(p));
    mag = n+numel(p)+(1:numel(d));
    Z = zeros(mag(end),'like',1j);
    Args = {Geom.Nodes.',uint32(Mesh.tri-1).',Mesh.rc.',Mesh.Normal.', ...
            Mesh.A.',uint32(Mesh.RWG-1).',Mesh.l.'};
    b = zeros(size(Z,1),1);

    Y0 = 0;
    q = find(Mesh.M);
    u = Mesh.M(q);
    k0 = 2*pi*f/P.c0;
    for region = 1:2
        if region==1
            index = (1:n).';
            nr = sqrt(P.er*(1-1j*P.loss));
        else
            index = out;
            nr = 1;
        end
        eta = P.eta/nr;
        k = complex(k0*nr);
        src = uint32((0:numel(index)-1).');
        A = -fm_EJ_fn(Args{:},src,src,k,complex(eta),P.plan);
        K = fm_HJ_fn(Args{:},uint32(d-1),src,k,P.plan);
        A = (A+A.')/2;
        % Prescribed M in V/m. No eta0 scaling for its electric field.
        L = fm_HJ_fn(Args{:},uint32(q-1),src,k,P.plan);
        b(index) = b(index) - L*Mesh.M(q);
        b(mag) = b(mag) + P.eta/eta^2*A(d,q)*Mesh.M(q);
        Y0 = Y0 + u.'*A(q,q)*u/eta^2;
        Z(index,index) = Z(index,index)+A;
        Z(index,mag) = Z(index,mag)+P.eta*K;
        Z(mag,index) = Z(mag,index)+P.eta*K.';
        Z(mag,mag) = Z(mag,mag)-(P.eta/eta)^2*A(d,d);
    end
end

function [Geom,Mesh] = PatchMesh(P,N)
% Match opposite faces and split the substrate surface at all metal edges.
    W = P.W; L = P.L; h = P.h; B = P.B; w = P.w;
    x = unique([-linspace(W/2,B/2,N+1), -linspace(w/2,W/2,N+1), ...
                 linspace(w/2,W/2,N+1), linspace(W/2,B/2,N+1)]);
    y = unique([linspace(-B/2,P.y,2), linspace(P.y,-L/2,N+1), ...
                linspace(-L/2,L/2,2*N+1), linspace(L/2,B/2,N+1)]);
    [X,Y,Z] = ndgrid(x,y,[0 h]);
    Nodes = [X(:) Y(:) Z(:)];
    A = reshape(1:numel(X),size(X));
    Faces = {A(:,:,1),A(:,:,2),squeeze(A(1,:,:)),squeeze(A(end,:,:)), ...
             squeeze(A(:,1,:)),squeeze(A(:,end,:))};
    Tri = [];
    for f = 1:6
        F = Faces{f};
        a = F(1:end-1,1:end-1); b = F(2:end,1:end-1);
        c = F(2:end,2:end);     d = F(1:end-1,2:end);
        Tri = [Tri; a(:) b(:) c(:); a(:) c(:) d(:)];
    end
    for pass = 1:P.level
        [Nodes,Tri] = SplitMesh(Nodes,Tri,P,false);
    end
    for pass = 1:P.port
        [Nodes,Tri] = SplitMesh(Nodes,Tri,P,true);
    end
    r1 = Nodes(Tri(:,1),:); r2 = Nodes(Tri(:,2),:); r3 = Nodes(Tri(:,3),:);
    flip = sum(cross(r2-r1,r3-r1,2).*(r1-[0 0 h/2]),2)<0;
    Tri(flip,[2 3]) = Tri(flip,[3 2]);
    rc = (r1+r2+r3)/3;
    Patch = abs(rc(:,3)-h)<1e-12 & abs(rc(:,1))<W/2 & abs(rc(:,2))<L/2;
    Line = abs(rc(:,3)-h)<1e-12 & abs(rc(:,1))<w/2 & rc(:,2)>P.y & rc(:,2)<-L/2;
    Patch = Patch | Line;
    % The port replaces the corresponding dielectric boundary panels.
    % No overlapping sheet or third triangle is added at the contacts.
    FeedTri = find(abs(rc(:,2)-P.y)<1e-12 & abs(rc(:,1))<w/2);
    assert(numel(FeedTri)==2*4^P.port)
    Metal = Patch | rc(:,3)==0;
    Metal(FeedTri) = true;
    [RWG,Junction] = BuildListOfRWG(Nodes,Tri);
    assert(isempty(Junction) && size(RWG,1)*2==size(Tri,1)*3);
    Mesh.Patch = find(Patch);
    Mesh.PEC = find(Metal(RWG(:,5)) & Metal(RWG(:,6)));
    Mesh.Diel = find(~Metal(RWG(:,5)) & ~Metal(RWG(:,6)));
    Mesh.nSurface = size(RWG,1);

    Geom.Nodes = Nodes;
    Mesh.tri = Tri;
    Mesh.RWG = RWG;
    Mesh.r1 = Nodes(Tri(:,1),:);
    Mesh.r2 = Nodes(Tri(:,2),:);
    Mesh.r3 = Nodes(Tri(:,3),:);
    Mesh.rc = (Mesh.r1+Mesh.r2+Mesh.r3)/3;
    [Mesh.A,Mesh.Normal] = AreaNormalTriangle(Mesh.r1,Mesh.r2,Mesh.r3);
    Mesh = GetRWGCommonEdgeLengths(Geom,Mesh);
    Mesh = GetCommonEdgeCenters(Geom,Mesh);
    % Integrate a uniform 1 V/h impressed field on the rectangular port.
    % By reciprocity the same weights extract the mean current across it.
    Mesh.V = zeros(size(RWG,1),1);
    for side = 1:2
        t = RWG(:,side+4);
        dz = Mesh.rc(t,3)-Nodes(RWG(:,2*side-1),3);
        Mesh.V = Mesh.V + (3-2*side)*Mesh.l.*dz.*ismember(t,FeedTri)/(2*h);
    end
    % The delivered current uses J_in - J_out. Shared traces at
    % the dielectric junction cancel, including the lateral port edges.
    p = Mesh.PEC;
    weights = Mesh.V(p);
    assert(abs(sum(Mesh.A(FeedTri))-w*h)<1e-16)
    Mesh.V(:) = 0;
    Mesh.V(p) = weights;
    Mesh.V = [Mesh.V; -weights];
    % At y=-B/2, M=-n x E = xhat/h. Fit normal fluxes on
    % the port edges. Shared lateral RWGs extend onto the sidewall.
    Mesh.M = zeros(size(RWG,1),1);
    for side = 1:2
        t = RWG(:,side+4);
        ix = find(ismember(t,FeedTri));
        a = Nodes(RWG(ix,2),:);
        tangent = Nodes(RWG(ix,4),:)-a;
        tangent = tangent./vecnorm(tangent,2,2);
        r = a-Nodes(RWG(ix,2*side-1),:);
        nu = r-sum(r.*tangent,2).*tangent;
        nu = nu./vecnorm(nu,2,2);
        Mesh.M(ix) = (3-2*side)*nu(:,1)/h;
    end
    [m,ids] = GetCurCentroids(Geom,Mesh,Mesh.M,1:numel(Mesh.M));
    assert(norm(h*m(ismember(ids,FeedTri),:)-[1 0 0],'fro')<1e-10)
end

function [X,T] = SplitMesh(X,T,P,port)
% Mark both triangles sharing each radiating edge segment. The line
% connection at the centre of the fed edge is continuous metal.
    E = sort([T(:,[1 2]); T(:,[2 3]); T(:,[3 1])],2);
    [U,~,ic] = unique(E,'rows');
    ids = reshape(ic,[],3);
    a = X(U(:,1),:); b = X(U(:,2),:);
    m = (a+b)/2;
    onEdge = abs(m(:,3)-P.h)<1e-12 & abs(abs(m(:,2))-P.L/2)<1e-12 ...
        & abs(a(:,2)-b(:,2))<1e-12 & abs(m(:,1))<P.W/2 ...
        & (m(:,2)>0 | abs(m(:,1))>P.w/2);
    mark = any(onEdge(ids),2);
    if port
        % Split every port triangle and the dielectric triangles across
        % its two vertical sides. Split neighbours only for conformity.
        rc = (X(T(:,1),:)+X(T(:,2),:)+X(T(:,3),:))/3;
        wall = abs(rc(:,2)-P.y)<1e-12;
        feed = wall & abs(rc(:,1))<P.w/2;
        mark = wall & any(ismember(ids,ids(feed,:)),2);
        assert(nnz(mark)>nnz(feed))
    end
    split = unique(ids(mark,:));
    id = zeros(size(U,1),1);
    id(split) = size(X,1)+(1:numel(split));
    X = [X; m(split,:)];
    new = id(ids);
    out = T(~any(new,2),:);
    for j = find(any(new,2)).'
        v = T(j,:); q = new(j,:);
        switch nnz(q)
            case 1
                k = find(q);
                u = v(mod(k-1+(0:2),3)+1);
                t = [u(1) q(k) u(3); q(k) u(2) u(3)];
            case 2
                k = find(~q);
                ix = mod(k+(0:2),3)+1;
                u = v(ix); s = q(ix);
                t = [u(1) s(1) u(3); s(1) u(2) s(2); s(1) s(2) u(3)];
            case 3
                t = [v(1) q(1) q(3); q(1) v(2) q(2); q(3) q(2) v(3); q];
        end
        out = [out; t];
    end
    T = out;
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


