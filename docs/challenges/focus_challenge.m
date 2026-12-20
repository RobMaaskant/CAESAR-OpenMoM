function report=focus_challenge(root,out)
% FOCUS_CHALLENGE  MATLAB + compiled CAESAR OpenMoM, absolute input paths.
% Example: restoredefaultpath; report=focus_challenge(repo,results)
% Maximize the target |Ex| under one watt total accepted time-average power.
% No peak-voltage, per-port match, polarization-purity or sidelobe constraint.
% Source model follows Example 1: ideal balanced voltage discontinuities,
% PEC in free space, SI, exp(+jwt), peak phasors and Z=-<f,EJ(f)>.
old=path; guard=onCleanup(@()path(old)); %#ok<NASGU>
mexdir=fullfile(root,'src','c','mex');
addpath(genpath(fullfile(root,'src','matlab','functions')),mexdir)
assert(strcmpi(which('fm_EJ_fn'),fullfile(mexdir,['fm_EJ_fn.' mexext])))
if ~isfolder(out), mkdir(out); end
c=LoadConstants; c.Freq=1e9; lam=c.c0/c.Freq; k=2*pi/lam;
report.matlab=version; report.platform=computer;
cc=mex.getCompilerConfigurations('C','Selected');
if ~isempty(cc), report.selectedC=[cc.Name ' ' cc.Version]; end
report.model='5 by 5 x-directed PEC strips in xy, center-fed, free space, 1 GHz';
report.lambda_mm=lam*1e3; report.pitch_lambda=.6;
report.length_lambda=.48; report.width_lambda=.009;
[X,Y]=meshgrid((-2:2)*.6); centers=[X(:) Y(:) zeros(numel(X),1)];
target=[.35 -.25 1.35]; report.target_lambda=target;
report.centers_lambda=centers;
cases=[12 1 7;20 1 7;20 1 21;28 1 21;16 2 21;20 2 21];
for j=1:size(cases,1)
    [mesh(j),m,g,c,V,I,a,Yport,h]=design(centers*lam,target*lam,c,lam,cases(j,:)); %#ok<AGROW>
    disp(mesh(j))
end
report.mesh=mesh; report.final=mesh(end);
report.vabs_V=abs(V(:,1)); report.phase_deg=angle(V(:,1))*180/pi;
report.iabs_A=abs(I(:,1)); report.currentPhase_deg=angle(I(:,1))*180/pi;
report.portPower_W=.5*real(conj(I(:,1)).*V(:,1));
% Sparse direct MEX checks use tiny Cartesian testing RWGs. A separate
% three-point source integration of the electric dyadic generates the maps.
ax=(-30:30)/20; [X,Y]=meshgrid(ax);
p=lam*[X(:) Y(:) target(3)*ones(numel(X),1)];
E=planeEx(g,m,a,k,c.Eta0,p);
[~,idx]=min(vecnorm(p-target*lam,2,2)); assert(norm(p(idx,:)-target*lam)<1e-12)
ix=reshape(1:numel(X),size(X)); ix=ix(1:5:end,1:5:end); ix=[ix(:);idx];
c.IntegPlanEFIE=[Inf 1 7 0];
for j=1:3
    F=NearField_MoMEngine(c,g,m,1:size(a,1),a(:,j),'J',p(ix,:),'E',1,complex(k));
    direct(:,j)=F.E(:,1); %#ok<AGROW>
end
report.nCheck=numel(ix);
report.mapError=vecnorm(E(ix,:)-direct)./vecnorm(direct);
report.targetError=abs(direct(end,:)-h*V)./abs(direct(end,:));
report.axis_lambda=ax;
names={'focus_Vpm','broad_Vpm','geometric_Vpm'};
for j=1:3
    report.(names{j})=round(reshape(abs(E(:,j)),size(X)),6);
end
[report.peak_Vpm,i]=max(abs(E(:,1)));
report.peak_lambda=p(i,:)/lam; report.offset_lambda=norm(p(i,:)/lam-target);
report.pass=all([mesh.residual]<1e-8) && max(report.mapError)<1e-3 && ...
    max(report.targetError)<1e-5 && max(abs(mesh(end).accepted_W-1))<1e-8 && ...
    abs(mesh(end).focus_Vpm/mesh(end-1).focus_Vpm-1)<.02 && ...
    mesh(end).focus_Vpm>=max(mesh(end).broad_Vpm,mesh(end).geometric_Vpm);
save(fullfile(out,'solution.mat'),'g','m','a','c','V','I','Yport','h','E','direct','p','ix')
fid=fopen(fullfile(out,'focus.json'),'wt'); assert(fid>=0)
closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(report));
end

function [s,m,g,c,V,I,a,Y,h]=design(centers,target,c,lam,opt)
n=opt(1); b=opt(2); q=opt(3);
k=2*pi/lam; eta=c.Eta0;
plan=[.01*lam q q 3;.30*lam 7 7 2;.40*lam 3 3 1;Inf 3 7 0];
c.IntegPlanEFIE=plan;
[m,g,cut]=gridmesh(.48*lam,centers,.009*lam,n,b);
N=size(m.RWG,1); K=size(centers,1); src=uint32((0:N-1).');
Z=block(m,g,src,src,k,eta,plan);
B=zeros(N,K);
for j=1:K
    port=cut(:,n/2,j); B(port,j)=m.l(port);
end
A=Z\B; Y=B.'*A; % input currents in A per peak V on each port
% Ex at target by one tiny x-polarized RWG, as in NearField_MoMEngine.
L=lam/1e6;
[mt,gt]=GenerateNearFieldMesh(target,L);
[mt,gt]=CombineDisjointMeshes(m,g,mt,gt);
T=-6/L^2*block(mt,gt,src,uint32(N),k,eta,[Inf 1 7 0]);
h=T*A;
% P=.5 real(V^H Y V)=V^H W V. Cauchy-Schwarz in this inner product
% gives optimal V proportional to W^{-1} h^H, not just phase conjugation.
W=(Y+Y')/4; [~,flag]=chol(W); assert(flag==0)
u=W\h'; bound=sqrt(real(h*u));
r=vecnorm(centers-target,2,2);
V=[u ones(K,1) exp(1i*k*r)];
V=V./sqrt(real(sum(conj(V).*(W*V),1)));
I=Y*V; a=A*V; fields=abs(h*V);
s=struct('n',n,'b',b,'q',q,'triangles',size(m.tri,1),'rwg',N,...
    'focus_Vpm',fields(1),'broad_Vpm',fields(2),'geometric_Vpm',fields(3),...
    'overBroad_dB',20*log10(fields(1)/fields(2)),...
    'overGeometric_dB',20*log10(fields(1)/fields(3)),...
    'bound_Vpm',bound,'accepted_W',.5*real(sum(conj(V).*I,1)),...
    'residual',norm(Z*A-B,'fro')/norm(B,'fro'),'condition',cond(W),...
    'reciprocity',norm(Y-Y.','fro')/norm(Y,'fro'));
end

function Z=block(m,g,src,obs,k,eta,plan)
assert(all(double([src;obs])<size(m.RWG,1)) && all(isfinite(g.Nodes),'all') && ...
    all(m.A>0) && all(m.l>0) && all(isfinite([m.Normal m.rc]),'all') && ...
    all(m.RWG(:,1:4)<=size(g.Nodes,1),'all') && all(m.RWG(:,5:6)<=size(m.tri,1),'all'))
Z=-fm_EJ_fn(g.Nodes.',uint32(m.tri-1).',m.rc.',m.Normal.',m.A.',...
    uint32(m.RWG-1).',m.l.',src,obs,complex(k),complex(eta),plan);
assert(isequal(size(Z),[numel(obs) numel(src)]) && all(isfinite(Z),'all'))
end

function E=planeEx(g,m,a,k,eta,p)
% EJ = -jk eta (I+grad grad/k^2) G J. Integrate the linear RWGs at
% three barycentric points (2/3,1/6,1/6 and permutations) per triangle.
R=m.RWG; t=[R(:,5);R(:,6)]; N=size(m.tri,1);
r=[m.r1;m.r2;m.r3]/2+repmat(m.rc,3,1)/2;
for j=1:size(a,2)
    u=[a(:,j);-a(:,j)].*[m.l;m.l]/2;
    S=sparse(t,1:numel(t),u,N,numel(t));
    D=full(sum(S,2)); B=S*g.Nodes([R(:,1);R(:,3)],:);
    J(:,:,j)=(r.*repmat(D,3,1)-repmat(B,3,1))/3; %#ok<AGROW>
end
Jx=squeeze(J(:,1,:)); Jy=squeeze(J(:,2,:));
E=zeros(size(p,1),size(a,2));
for j=1:48:size(p,1)
    ii=j:min(j+47,size(p,1));
    x=p(ii,1)-r(:,1).'; y=p(ii,2)-r(:,2).';
    d=sqrt(x.^2+y.^2+p(ii,3).^2);
    z=1./(k*d);
    G=-1i*k*eta/(4*pi)*exp(-1i*k*d)./d;
    C=G.*(-1+3i*z+3*z.^2).*x./d.^2;
    E(ii,:)=(G.*(1-1i*z-z.^2)+C.*x)*Jx+(C.*y)*Jy;
end
end

function [m,g,cut]=gridmesh(L,centers,w,n,b)
K=size(centers,1);
[u,v]=ndgrid(linspace(-.5,.5,n+1),linspace(-.5,.5,b+1));
X=u(:)*L+centers(:,1).'; Y=w*v(:)+centers(:,2).';
p=[X(:) Y(:) zeros(numel(X),1)];

    id=reshape(1:numel(X),n+1,b+1,K);
    j=id(1:n,1:b,:); j=j(:);
    t=[j j+1 j+n+2;j j+n+2 j+n+1];
    [R0,J]=BuildListOfRWG(p,t); assert(isempty(J))
    assert(all(sort(t(R0(:,5),:),2)==sort(R0(:,[1 2 4]),2),'all') && ...
           all(sort(t(R0(:,6),:),2)==sort(R0(:,[3 2 4]),2),'all'))
    e=id(2:n,1:b,:); e=permute(e,[2 1 3]);
    [ok,h]=ismember([e(:) e(:)+n+1],sort(R0(:,[2 4]),2),'rows');
    assert(all(ok))
    flip=h(p(R0(h,1),1)>p(R0(h,3),1));
    R0(flip,:)=R0(flip,[3 2 1 4 6 5]);
    R=R0; cut=reshape(h,b,n-1,K);
g.Nodes=p; g.Polygons=[]; g.ResolutionBoundaryNodes=[]; g.Ports.VoltageGap.Pos=centers;
m.tri=t; m.RWG=R; m.Ports.VoltageGap.RWGPortIndex=reshape(cut(:,n/2,:),1,[]);
m.r1=p(t(:,1),:); m.r2=p(t(:,2),:); m.r3=p(t(:,3),:);
m.rc=(m.r1+m.r2+m.r3)/3;
[m.A,m.Normal]=AreaNormalTriangle(m.r1,m.r2,m.r3);
m.rCommonEdge=(p(R(:,2),:)+p(R(:,4),:))/2;
m.l=vecnorm(p(R(:,2),:)-p(R(:,4),:),2,2);
m.CellSize=[]; m.TriFromPolygonNo=zeros(size(t,1),1);
assert(all(isfinite([p(:);m.rc(:);m.A(:);m.l(:);m.Normal(:)])) && all(m.A>0) && ...
    all(m.Normal(:,3)>.99999) && all(m.l>0) && size(R,2)==6 && size(t,2)==3)
end


