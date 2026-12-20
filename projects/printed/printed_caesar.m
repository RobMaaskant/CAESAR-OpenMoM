function d=printed_caesar(root,out)
% Adapted from CAESAR OpenMoM SolveFlushPatch.m (MIT, see source LICENSE).
% Two flush gap sheets on +z, no ground. exp(+jwt), SI.
p0=path; cleanup=onCleanup(@()path(p0));
assert(isfolder(out)&&isempty(dir(fullfile(out,'caesar*.mat')))&&~isfile(fullfile(out,'caesar.json')),'Use a fresh output folder')
[ok,attr]=fileattrib(root);assert(ok);root=attr.Name;
addpath(genpath(fullfile(root,'src','matlab','functions')),fullfile(root,'src','c','mex'));
for name={'fm_EJ_fn','fm_HJ_fn'}
    assert(strcmpi(which(name{1}),fullfile(root,'src','c','mex',[name{1} '.' mexext])))
end
P=LoadConstants; P.eta=P.Eta0; P.er=2.2; P.loss=0;
d.matlab=version; d.model='OpenMoM EFIE/PMCHWT experimental sheet reaction';
cc=mex.getCompilerConfigurations('C','Selected');
if ~isempty(cc),d.compiler=[cc.Name ' ' cc.Version];end
cases=[6 2 1;6 2 2;8 2 2];
for ii=1:size(cases,1)
    [Geom,Mesh]=pair_mesh(cases(ii,1),cases(ii,2),cases(ii,3));
    a=max(Mesh.l);
    P.plan=[.85*a 64 7 3;1.8*a 7 7 2;Inf 3 3 0];
    n=Mesh.nSurface; p=Mesh.PEC; di=Mesh.Diel;
    ext=(1:n).';ext(p)=n+(1:numel(p));
    mag=n+numel(p)+(1:numel(di));
    v=zeros(mag(end),2);v(1:size(Mesh.V,1),:)=Mesh.V;
    freqs=1;
    if ii==size(cases,1), freqs=[1 .9 1.1]; end
    for jj=1:numel(freqs)
        f=freqs(jj)*1e9;
        fprintf('Case %d, %.2f GHz, %d unknowns\n',ii,f/1e9,size(v,1))
        [Z,b,Y0]=SolvePatch(P,Geom,Mesh,f);
        rhs=b+v/2; X=Z\rhs;
        Y=Y0+rhs.'*X;
        S=(eye(2)-50*Y)/(eye(2)+50*Y);
        Yjump=v.'*X; Sj=(eye(2)-50*Yjump)/(eye(2)+50*Yjump);
        V=(eye(2)+S)*[1;0]; % 1 V peak incident wave, passive matched neighbor
        src.Jout=X(ext,:)*V;
        src.Mout=Mesh.M*V;
        src.Mout(di)=src.Mout(di)+P.eta*X(mag,:)*V;
        src.Pin=.5*real(V'*Y*V);
        a1=(-180:180).'; t=sind(a1);z=cosd(a1);o=0*t;
        [G,eff,rad]=Radiation(P,Geom,Mesh,src,f,[t o z;o t z]);
        info=struct('GHz',f/1e9,'nxArm',cases(ii,1),'portLevel',cases(ii,3),...
          'unknowns',size(Z,1),'triangles',size(Mesh.tri,1),'residual',norm(Z*X-rhs,'fro')/norm(rhs,'fro'),...
          'reciprocity',abs(S(1,2)-S(2,1)),'symmetry',abs(S(1,1)-S(2,2)),...
          'accepted',src.Pin,'radiated',rad,'eff',eff,'gain',10*log10(G(181)),...
          'S11',ri(S(1,1)),'S21',ri(S(2,1)),'jump11',ri(Sj(1,1)),'jump21',ri(Sj(2,1)));
        disp(info)
        d.records(ii+jj-1)=info;
        if jj==1
            d.angle=a1; d.xz=10*log10(max(G(1:361),1e-10));d.yz=10*log10(max(G(362:end),1e-10));
        end
        save(fullfile(out,sprintf('caesar_%d_%d.mat',ii,jj)),'P','Geom','Mesh','Y','S','Sj','X','src','G','info')
        fid=fopen(fullfile(out,'caesar.json'),'w');fprintf(fid,'%s',jsonencode(d));fclose(fid);
        clear Z
    end
end
end

function v=ri(x)
v=[real(x) imag(x)];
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
    b = zeros(size(Z,1),2);

    Y0 = 0;
    q = find(any(Mesh.M,2));
    u = Mesh.M(q,:);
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
        b(index,:) = b(index,:) - L*Mesh.M(q,:);
        b(mag,:) = b(mag,:) + P.eta/eta^2*A(d,q)*Mesh.M(q,:);
        Y0 = Y0 + u.'*A(q,q)*u/eta^2;
        Z(index,index) = Z(index,index)+A;
        Z(index,mag) = Z(index,mag)+P.eta*K;
        Z(mag,index) = Z(mag,index)+P.eta*K.';
        Z(mag,mag) = Z(mag,mag)-(P.eta/eta)^2*A(d,d);
    end
end

function [Geom,Mesh]=pair_mesh(nx,ny,level)
    x=[0.002 linspace(.002,.060,nx+1) .072];x=unique([-x x]);
    y=unique([linspace(0,.032,nx-2),linspace(.032,.040,ny+1),.048,.056]);y=unique([-y y]);
    [X,Y,Z]=ndgrid(x,y,[-.006 0]);
    Nodes = [X(:) Y(:) Z(:)];
    A = reshape(1:numel(X),size(X));
    Faces = {A(:,:,1),A(:,:,2),squeeze(A(1,:,:)),squeeze(A(end,:,:)), ...
             squeeze(A(:,1,:)),squeeze(A(:,end,:))};
    Tri = [];
    for f = 1:6
        F = Faces{f};
        a = F(1:end-1,1:end-1); b = F(2:end,1:end-1);
        c = F(2:end,2:end);     d = F(1:end-1,2:end);
        % Mirror the panel diagonals on each face.
        [i,j]=ndgrid(1:size(a,1),1:size(a,2));
        swap=xor(i>(size(a,1)+1)/2,j>(size(a,2)+1)/2);
        t1=[a(:) b(:) c(:)];t2=[a(:) c(:) d(:)];
        t1(swap(:),:)=[a(swap) b(swap) d(swap)];
        t2(swap(:),:)=[b(swap) c(swap) d(swap)];
        Tri=[Tri;t1;t2];
    end
    for pass=1:level
        [Nodes,Tri]=split_feed(Nodes,Tri);
    end
    r1=Nodes(Tri(:,1),:);r2=Nodes(Tri(:,2),:);r3=Nodes(Tri(:,3),:);
    flip=sum(cross(r2-r1,r3-r1,2).*(r1+[0 0 .003]),2)<0;
    Tri(flip,[2 3])=Tri(flip,[3 2]);
    rc=(r1+r2+r3)/3;
    Metal=rc(:,3)==0 & abs(rc(:,1))<.060 & abs(abs(rc(:,2))-.036)<.004;
    [RWG,Junction] = BuildListOfRWG(Nodes,Tri);
    assert(isempty(Junction) && size(RWG,1)*2==size(Tri,1)*3);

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
    assert(all(isfinite(Nodes),'all')&&all(Mesh.A>0)&&all(Mesh.l>0))
    assert(all(abs(vecnorm(Mesh.Normal,2,2)-1)<1e-9))
    assert(isequal(sort(RWG(:,[1 2 4]),2),sort(Tri(RWG(:,5),:),2)))
    assert(isequal(sort(RWG(:,[3 2 4]),2),sort(Tri(RWG(:,6),:),2)))
    p=Mesh.PEC;n=size(RWG,1); gap=.004;
    Mesh.V=zeros(n+numel(p),2);Mesh.M=zeros(n,2);
    for port=1:2
        y0=.072*port-.108;
        feed=Metal & abs(rc(:,1))<gap/2 & abs(rc(:,2)-y0)<.004;
        assert(abs(sum(Mesh.A(feed))-8e-3*gap)<1e-14)
        v=zeros(n,1);
        for side=1:2
            t=RWG(:,side+4);
            dx=rc(t,1)-Nodes(RWG(:,2*side-1),1);
            v=v+(3-2*side)*Mesh.l.*dx.*feed(t)/(2*gap);
            ix=find(feed(t));
            a=Nodes(RWG(ix,2),:);
            tangent=Nodes(RWG(ix,4),:)-a;
            tangent=tangent./vecnorm(tangent,2,2);
            r=a-Nodes(RWG(ix,2*side-1),:);
            nu=r-sum(r.*tangent,2).*tangent; nu=nu./vecnorm(nu,2,2);
            % n=z, impressed gap E=x/gap. M=-n cross E=-y/gap.
            Mesh.M(ix,port)=-(3-2*side)*nu(:,2)/gap;
        end
        Mesh.V(p,port)=v(p);Mesh.V(n+(1:numel(p)),port)=-v(p);
        [m,ids]=GetCurCentroids(Geom,Mesh,Mesh.M(:,port),1:n);
        assert(norm(gap*m(feed(ids),:)-[0 -1 0],'fro')<1e-9)
    end
end

function [X,T]=split_feed(X,T)
    E = sort([T(:,[1 2]); T(:,[2 3]); T(:,[3 1])],2);
    [U,~,ic] = unique(E,'rows');
    ids = reshape(ic,[],3);
    a = X(U(:,1),:); b = X(U(:,2),:);
    m = (a+b)/2;
    rc=(X(T(:,1),:)+X(T(:,2),:)+X(T(:,3),:))/3;
    feed=rc(:,3)==0 & abs(rc(:,1))<.002 & abs(abs(rc(:,2))-.036)<.004;
    mark=any(ismember(ids,ids(feed,:)),2);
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
