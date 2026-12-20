function d=printed_modes(out)
% Combine the two stored voltage solutions at 1 GHz, without assembly.
assert(~isfile(fullfile(out,'modes.json')),'Use a fresh output folder')
load(fullfile(out,'caesar_3_1.mat'),'P','Geom','Mesh','Y','S','X','info')
assert(info.GHz==1 && info.nxArm==8)
n=Mesh.nSurface; p=Mesh.PEC; di=Mesh.Diel;
ext=(1:n).';ext(p)=n+(1:numel(p));
mag=n+numel(p)+(1:numel(di));
a1=(-180:180).'; t=sind(a1);z=cosd(a1);o=0*t;
excite=[1 1 1;0 1 -1];
for ii=1:3
    a=excite(:,ii)/norm(excite(:,ii)); % total incident power 10 mW
    V=(eye(2)+S)*a;
    src.Jout=X(ext,:)*V;
    src.Mout=Mesh.M*V;
    src.Mout(di)=src.Mout(di)+P.eta*X(mag,:)*V;
    src.Pin=.5*real(V'*Y*V);
    [G,eff,rad]=Radiation(P,Geom,Mesh,src,1e9,[t o z;o t z]);
    assert(abs(.01*(1-norm(S*a)^2)-src.Pin)<1e-10)
    db=10*log10(max(G,1e-14));
    if ii==1
        assert(abs(info.gain-db(181))<1e-8)
        continue
    end
    b=S*a; gamma=b(1)/a(1);
    [peak,idx]=max(db(362:end));
    d(ii-1)=struct('phase',180*(ii-2),'active',[real(gamma) imag(gamma)],...
        'accepted',src.Pin,'radiated',rad,'eff',eff,'gain',db(181),...
        'peakYZ',peak,'angleYZ',a1(idx),'xz',db(1:361),'yz',db(362:end));
    disp(d(ii-1))
end
fid=fopen(fullfile(out,'modes.json'),'w');fprintf(fid,'%s',jsonencode(d));fclose(fid);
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
