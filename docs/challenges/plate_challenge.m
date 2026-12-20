function d = plate_challenge(root,out)
% PLATE_CHALLENGE  TE monostatic backscatter of a free-space PEC sheet.
% Pass absolute paths to the CAESAR OpenMoM root (built MEX) and output.
% Example: restoredefaultpath; plate_challenge(root,out)
% Peak fields, exp(+jwt), phase origin at centre. No toolboxes required.
old=path; cleanup=onCleanup(@()path(old)); %#ok<NASGU>
addpath(genpath(fullfile(root,'src','matlab','functions')),fullfile(root,'src','c','mex'));
assert(strcmpi(which('fm_EJ_fn'),fullfile(root,'src','c','mex',['fm_EJ_fn.' mexext])))
if ~isfolder(out), mkdir(out); end
d.matlab=version; d.platform=computer;
cc=mex.getCompilerConfigurations('C','Selected');
d.compiler='prebuilt MEX, compiler unavailable';
if ~isempty(cc), d.compiler=[cc.Name ' ' cc.Version ' (selected)']; end
c=LoadConstants; d.freq_Hz=1e9; L=c.c0/d.freq_Hz; d.lambda_m=L;
eta=c.Eta0; k=2*pi/L; d.eta_ohm=eta;
th=-90:0.5:90; d.theta_deg=th; d.current_deg=[0 60 90];
% PO current y*2*cos(theta)/eta * exp(+jk*x*sin(theta)).
% Monostatic return doubles the phase gradient across the 2L width.
u=4*pi*sind(th); s=ones(size(u)); q=u~=0; s(q)=sin(u(q))./u(q);
d.po_m2=4*pi*(2*L^2/L)^2*(cosd(th).*s).^2;
levels=[8 12 12 16 20];
for pass=1:numel(levels)
    started=tic; n=levels(pass); [g,m]=plate_mesh(n,L);
    b=size(m.RWG,1); ids=uint32(0:b-1).'; h=max(m.l);
    far=3; if pass==3, far=7; end
    plan=[1.1*h 64 7 3; 2.5*h 7 7 0; Inf far far 0];
    fprintf('n=%d, %d unknowns, far rule %d\n',n,b,far)
    Z=-fm_EJ_fn(g.Nodes.',uint32(m.tri-1).',m.rc.',m.Normal.',m.A.',...
        uint32(m.RWG-1).',m.l.',ids,ids,complex(k),complex(eta),plan);
    assert(isequal(size(Z),[b b]) && all(isfinite(Z),'all'))
    % A single factorization covers every incidence. Bilinear receive
    % testing uses the SAME exponential. Complex conjugation here would
    % give forward scatter instead of monostatic return.
    V=plane_rhs(g,m,k,sind(th));
    I=Z\V;
    F=-1i*k*eta/(4*pi)*sum(V.*I,1);
    r.n=n; r.triangles=size(m.tri,1); r.rwgs=b; r.far=far;
    r.rcs_m2=4*pi*abs(F).^2;
    r.residual=max(vecnorm(Z*I-V)./vecnorm(V));
    r.symmetry=max(abs(F-fliplr(F)))/max(abs(F));
    r.broadside_dBsm=10*log10(r.rcs_m2(th==0));
    r.grazing_dBsm=10*log10(r.rcs_m2(end));
    r.seconds=toc(started);
    fprintf('Peak normalized complex mirror error %.6g, residual %.6g\n',r.symmetry,r.residual)
    assert(all(isfinite(F)) && r.residual<1e-9)
    fprintf('Broadside %.5f, grazing %.5f dBsm; residual %.3g, time %.1f s\n',...
        r.broadside_dBsm,r.grazing_dBsm,r.residual,r.seconds)
    d.runs(pass)=r; fields(pass,:)=F; %#ok<AGROW>
    clear Z
end
d.mesh_change=vecnorm(diff(fields([1 2 4 5],:),1,1),2,2)./vecnorm(fields([2 4 5],:),2,2);
d.quad_change=norm(fields(3,:)-fields(2,:))/norm(fields(3,:));
d.nodes_m=g.Nodes(:,1:2); d.faces=m.tri;
sel=ismember(th,d.current_deg); A=I(:,sel);
d.J_mAm=zeros(size(m.tri,1),3);
for j=1:3
    [J,t]=GetCurCentroids(g,m,A(:,j),1:b);
    d.J_mAm(t,j)=1000*vecnorm(J,2,2);
end
d.extinction_W=0.5*real(sum(conj(A).*V(:,sel),1));
d.radiated_W=sphere_power(g,m,A,k,eta,20);
d.energy_error=abs(d.radiated_W./d.extinction_W-1);
d.sphere_change=abs(sphere_power(g,m,A,k,eta,16)./d.radiated_W-1);
disp(d)
save(fullfile(out,'plate_raw.mat'),'g','m','fields','A','d')
fid=fopen(fullfile(out,'plate.json'),'wt'); assert(fid>=0)
fileGuard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(d));
assert(max(d.energy_error)<0.005 && max(d.sphere_change)<1e-4)
assert(max([d.runs.symmetry])<1e-8)
assert(d.mesh_change(end)<0.02 && d.quad_change<0.005)
end

function [g,m]=plate_mesh(n,L)
% Alternate diagonals and use even cell counts to preserve both mirrors.
[x,y]=ndgrid((-n:n)*L/n,(-n/2:n/2)*L/n);
g.Nodes=[x(:) y(:) zeros(numel(x),1)];
ix=reshape(1:numel(x),size(x)); a=ix(1:end-1,1:end-1);
[i,j]=ndgrid(1:2*n,1:n); p=mod(i(:)+j(:),2)==0;
a=a(:); b=a+1; d=a+2*n+1; c=d+1;
% The 64-point near rule uses barycentrics (1-u,u*(1-v),u*v).
% Put the right angle first so both mirror operations preserve that rule.
t=[b(p) c(p) a(p); d(p) a(p) c(p); a(~p) b(~p) d(~p); c(~p) d(~p) b(~p)];
m.tri=t; v=g.Nodes;
m.r1=v(t(:,1),:); m.r2=v(t(:,2),:); m.r3=v(t(:,3),:);
m.rc=(m.r1+m.r2+m.r3)/3;
[m.A,m.Normal]=AreaNormalTriangle(m.r1,m.r2,m.r3);
[R,junction]=BuildListOfRWG(v,t); m.RWG=R;
m=GetRWGCommonEdgeLengths(g,m);
assert(isempty(junction) && isequal(size(R),[6*n^2-3*n 6]))
assert(isequal(size(m.rc),[4*n*n 3]) && isequal(size(m.Normal),size(m.rc)))
assert(all(isfinite([v(:);m.rc(:);m.A(:);m.Normal(:);m.l(:);R(:)])))
assert(all(m.Normal(:,3)>0.999999) && all(m.A>0) && all(m.l>0))
assert(abs(sum(m.A)/(2*L^2)-1)<1e-12 && all(R>=1 & R==fix(R),'all'))
assert(all(R(:,1:4)<=size(v,1),'all') && all(R(:,5:6)<=size(t,1),'all'))
assert(isequal(sort(R(:,[1 2 4]),2),sort(t(R(:,5),:),2)))
assert(isequal(sort(R(:,[3 2 4]),2),sort(t(R(:,6),:),2)))
end

function [B,w]=rule7()
a=0.059715871789770; b=0.797426985353087;
B=[ones(1,3)/3; eye(3)*a+(1-eye(3))*(1-a)/2; eye(3)*b+(1-eye(3))*(1-b)/2];
w=[0.225 repmat(0.132394152788506,1,3) repmat(0.125939180544827,1,3)];
end

function V=plane_rhs(g,m,k,sx)
[B,w]=rule7(); V=zeros(size(m.RWG,1),numel(sx));
for side=1:2
    t=m.RWG(:,4+side); y0=g.Nodes(m.RWG(:,2*side-1),2);
    for j=1:7
        P=B(j,1)*m.r1(t,:)+B(j,2)*m.r2(t,:)+B(j,3)*m.r3(t,:);
        V=V+((3-2*side)*w(j)/2*m.l.*(P(:,2)-y0)).*exp(1i*k*P(:,1)*sx);
    end
end
end

function P=sphere_power(g,m,A,k,eta,N)
% Reconstruct the piecewise affine current first, then Fourier integrate
% and project transverse to each outgoing ray. No use of plane_rhs here.
T=size(m.tri,1); U=size(A,2); X=zeros(T,U); Y=X; slope=X;
for j=1:U
    [J,t]=GetCurCentroids(g,m,A(:,j),1:size(A,1));
    X(t,j)=J(:,1); Y(t,j)=J(:,2);
    z=m.l.*A(:,j);
    slope(:,j)=accumarray(reshape(m.RWG(:,5:6),[],1),[z;-z],[T 1])./(2*m.A);
end
% Gauss-Legendre on cos(theta), uniform azimuth.
q=1:N-1; q=q./sqrt(4*q.^2-1);
[W,mu]=eig(diag(q,1)+diag(q,-1),'vector');
[ct,phi]=ndgrid(mu,(0:2*N-1)*pi/N);
sx=sqrt(1-ct(:).^2).*cos(phi(:)); sy=sqrt(1-ct(:).^2).*sin(phi(:));
wt=repmat(2*W(1,:).'.^2,2*N,1)*pi/N;
[B,w]=rule7(); P=zeros(1,U);
for start=1:128:numel(sx)
    ix=start:min(start+127,numel(sx)); dx=sx(ix); dy=sy(ix);
    Fx=zeros(numel(ix),U); Fy=Fx;
    for j=1:7
        R=B(j,1)*m.r1+B(j,2)*m.r2+B(j,3)*m.r3;
        E=exp(1i*k*(dx*R(:,1).'+dy*R(:,2).')).*(w(j)*m.A.');
        Fx=Fx+E*(X+slope.*(R(:,1)-m.rc(:,1)));
        Fy=Fy+E*(Y+slope.*(R(:,2)-m.rc(:,2)));
    end
    P=P+wt(ix).'*(abs(Fx).^2+abs(Fy).^2-abs(dx.*Fx+dy.*Fy).^2);
end
P=P*(k*eta/(4*pi))^2/(2*eta);
end
