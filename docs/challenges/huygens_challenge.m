function report=huygens_challenge(root,out)
% HUYGENS_CHALLENGE  MATLAB + compiled CAESAR OpenMoM, absolute input paths.
% Example 1 strip source in vacuum, exp(+jwt), 1 V peak ideal delta gap.
% Outward normal n, Love currents Js=n x H and Ms=-n x E. Compare the
% fields from a point dyadic Green integral and direct RWG MEX probes.
old=path; vis=get(groot,'DefaultFigureVisible'); figs=findall(groot,'type','figure');
guard=onCleanup(@()restore(old,vis,figs)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off')
if ~isfolder(out), mkdir(out); end
mexdir=fullfile(root,'src','c','mex');
addpath(genpath(fullfile(root,'src','matlab','functions')),mexdir)
for name={'fm_EJ_fn','fm_HJ_fn'}
    assert(strcmpi(which(name{1}),fullfile(mexdir,[name{1} '.' mexext])))
end
[c,g,m,a,report]=dipole(root);
lam=c.c0/c.Freq; k=2*pi/lam; eta=c.Eta0;
report.matlab=version; report.platform=computer;
cc=mex.getCompilerConfigurations('C','Selected');
if ~isempty(cc), report.selectedC=[cc.Name ' ' cc.Version]; end
report.lambda_mm=lam*1e3;
report.model='Example 1 PEC strip 0.5 by 0.01 lambda, x axis in xy, 1 V peak, free space';
report.radius_lambda=.45; R=.45*lam;
assert(max(vecnorm(g.Nodes,2,2))<R)
report.outer_lambda=.8; report.inner_lambda=.2;
% One-point observation probes and seven-point RWG source integration.
% All direct samples are well separated from the source strip.
c.IntegPlanEFIE=[Inf 1 7 0]; c.IntegPlanMFIE=c.IntegPlanEFIE;
probe=@(p)NearField_MoMEngine(c,g,m,1:numel(a),a,'J',p,'EH',1,complex(k));
% Equal area Fibonacci directions, paired on inner and outer spheres.
N=128; i=(.5:1:N).'; z=1-2*i/N; phi=i*pi*(3-sqrt(5)); h=sqrt(1-z.^2);
dirs=[h.*cos(phi) h.*sin(phi) z];
pout=.8*lam*dirs; pin=.2*lam*dirs; ref=probe(pout);
report.probes=N;
orders=[6 10 14 20 28];
for j=1:numel(orders)
    n=orders(j);
    [d,w,mu,az]=sphereRule(n);
    p=R*d; area=w*R^2;
    S=probe(p); J=cross(d,S.H,2); M=-cross(d,S.E,2);
    assert(all(isfinite([J M]),'all'))
    P=.5*sum(area.*real(sum(cross(S.E,conj(S.H),2).*d,2)));
    [E,H]=fields(p,J.*area,M.*area,[pout;pin],k,eta);
    checks(j)=struct('n',n,'nodes',numel(w),'extE',norm(E(1:N,:)-ref.E,'fro')/norm(ref.E,'fro'),...
        'extH',norm(H(1:N,:)-ref.H,'fro')/norm(ref.H,'fro'),...
        'intE',norm(E(N+1:end,:),'fro')/norm(ref.E,'fro'),...
        'intH',norm(H(N+1:end,:),'fro')/norm(ref.H,'fro'),...
        'powerRatio',P/report.accepted_W); %#ok<AGROW>
    disp(checks(j))
end
report.checks=checks; report.mu=mu; report.azimuth_deg=az*180/pi;
report.J_mApm=reshape(1000*vecnorm(J,2,2),n,2*n);
report.M_Vpm=reshape(vecnorm(M,2,2),n,2*n);
alpha=(-180:2:180).'; u=[sind(alpha) cosd(alpha) zeros(size(alpha))];
cut=probe(.8*lam*u);
Ec=fields(p,J.*area,M.*area,.8*lam*u,k,eta);
report.alpha_deg=alpha;
report.Eref_Vpm=vecnorm(cut.E,2,2); report.Eeq_Vpm=vecnorm(Ec,2,2);
% Field map at z=0. Mask the near-surface region where a fixed smooth
% quadrature cannot resolve the nearly singular Green kernel.
ax=linspace(-1.1,1.1,89); [X,Y]=meshgrid(ax);
ok=abs(hypot(X,Y)-.45)>.16;
r=lam*[X(ok) Y(ok) zeros(nnz(ok),1)];
Emap=fields(p,J.*area,M.*area,r,k,eta);
map=nan(size(X)); map(ok)=vecnorm(Emap,2,2);
report.axis_lambda=ax; report.E_xy_Vpm=map;
report.pass=max([checks(end).extE checks(end).extH checks(end).intE checks(end).intH])<1e-3 ...
    && abs(checks(end).powerRatio-1)<.01;
save(fullfile(out,'solution.mat'),'g','m','a','c','p','J','M','area','pout','pin','ref','E','H','Emap')
fid=fopen(fullfile(out,'huygens.json'),'wt'); assert(fid>=0)
closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(report));
end

function [c,g,m,a,report]=dipole(root)
run(fullfile(root,'src','matlab','projects','Example1_dipole_antenna.m'))
assert(abs(Zant-(89.3257+41.1485i))<.05 && abs(MaxGain-2.1835)<.005 && abs(Pload*1e6-15.693658)<.02)
report=struct('ohm',[real(Zant) imag(Zant)],'gain_dBi',MaxGain,'accepted_W',Pin,...
    'residual',norm(Z*I-V)/norm(V),'rwg',numel(I),'triangles',size(Mesh.tri,1));
c=Const; g=Geom; m=Mesh; a=I;
end

function [d,w,mu,az]=sphereRule(n)
i=1:n-1; b=i./sqrt(4*i.^2-1);
[V,mu]=eig(diag(b,1)+diag(b,-1),'vector');
az=(0:2*n-1)*pi/n;
[U,P]=ndgrid(mu,az); s=sqrt(1-U(:).^2);
d=[U(:) s.*cos(P(:)) s.*sin(P(:))];
w=repmat(2*pi/n*V(1,:).'.^2,2*n,1);
assert(abs(sum(w)-4*pi)<1e-11 && all(w>0))
end

function [E,H]=fields(p,J,M,r,k,eta)
% Area weights already included. G=exp(-jkR)/(4piR).
% EJ=-jk*eta*(I+grad grad/k^2)G J, HJ=grad G x J.
% By duality EM=-HJ[M], HM=EJ[M]/eta^2 (main.tex Maxwell equations).
E=zeros(size(r)); H=E;
for i=1:size(r,1)
    D=r(i,:)-p; R=vecnorm(D,2,2); assert(all(R>0))
    u=D./R; t=k*R; G=exp(-1i*t)./(4*pi*R);
    A=-1i*k*G.*(1-1i./t-1./t.^2);
    B=-1i*k*G.*(-1+3i./t+3./t.^2);
    C=(-1i*k-1./R).*G;
    E(i,:)=sum(eta*(A.*J+(B.*sum(u.*J,2)).*u)-C.*cross(u,M,2),1);
    if nargout>1
        H(i,:)=sum((A.*M+(B.*sum(u.*M,2)).*u)/eta+C.*cross(u,J,2),1);
    end
end
end

function restore(old,vis,figs)
delete(setdiff(findall(groot,'type','figure'),figs))
set(groot,'DefaultFigureVisible',vis); path(old)
end

