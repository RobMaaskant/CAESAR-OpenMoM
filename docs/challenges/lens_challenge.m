function d=lens_challenge(root,out)
% PEC strip to dielectric sphere, fully coupled, peak 1 V exp(+jwt).
p=path; cleanup=onCleanup(@()path(p));
addpath(genpath(fullfile(root,'src','matlab','functions')),fullfile(root,'src','c','mex'));
for name={'fm_EJ_fn','fm_HJ_fn'}
    assert(strcmpi(which(name{1}),fullfile(root,'src','c','mex',[name{1} '.' mexext])))
end
if ~isfolder(out),mkdir(out);end
c=LoadConstants; lam=c.c0/1e9; eta=c.Eta0; k=2*pi/lam;
d.lambda=lam; d.matlab=version; d.model='OpenMoM EFIE + PMCHWT, coupled PEC strip and sphere';
d.radius=.4; d.epsr=2.25; m=sqrt(d.epsr);
cc=mex.getCompilerConfigurations('C','Selected');
if ~isempty(cc),d.compiler=[cc.Name ' ' cc.Version];end
[P,T,~,~,B]=strip(40,2,lam); P(:,3)=0;
dip=geo(P,T); nd=numel(dip.L); ia=1:nd;
plan=[.01*lam 7 7 3;.3*lam 7 7 2;Inf 7 7 0];
E=react(dip,ia,ia,k,eta,plan);
bare=-E\B;
[d.bare,d.xz,d.yz]=evaluate(dip,bare,0*bare,k,eta,B,0,0,norm(E*bare+B)/norm(B),true);
disp(d.bare)
for div=[4 6]
    [Q,F]=sphere_mesh(lam*d.radius,div);
    s=geo(Q,F); ns=numel(s.L); ids=1:ns; h=max(s.L);
    planS=[.9*h 7 7 3;2.5*h 7 7 0;Inf 3 3 0];
    if div==6,planS(3,2:3)=7;end
    [A,H]=react(s,ids,ids,k,eta,planS);
    [Ai,Hi]=react(s,ids,ids,k*m,eta/m,planS);
    % Unknowns [Jstrip; Js; jMs/eta], equations tested with E and j eta H.
    Z=[A+Ai 1j*(H+Hi)*eta;1j*(H+Hi)*eta A+d.epsr*Ai];
    fact=decomposition(Z,'lu');
    if div==4
        gaps=[.05 .10 .15 .20 .25 .30 .40 .50 .65 .80 1];
    else
        [~,best]=max([d.sweep.gain]); gaps=d.sweep(best).gap;
    end
    for ii=1:numel(gaps)
        gap=gaps(ii);
        allgeo=geo([P-[0 0 lam*(gap+d.radius)];Q],[T;F+size(P,1)]);
        assert(isequal(allgeo.R(ia,:),dip.R))
        assert(isequal(allgeo.R(nd+ids,:),s.R+[size(P,1)*ones(1,4) size(T,1) size(T,1)]))
        [Ec,Hc]=react(allgeo,ia,nd+ids,k,eta,plan);
        C=[Ec;1j*eta*Hc];
        % Reciprocal cross blocks use plain transpose (identical rules).
        K=-(fact\C);
        Jd=-(E+C.'*K)\B; X=K*Jd;
        res=norm([E*Jd+C.'*X+B;Z*X+C*Jd])/norm(B);
        J=[Jd;X(ids)]; M=[zeros(nd,1);-1j*eta*X(ns+ids)];
        [v,xz,yz,surface]=evaluate(allgeo,J,M,k,eta,B,gap,div,res,div==6);
        disp(v)
        if div==4
            d.sweep(ii)=v;
        else
            d.refined=v; d.xz(:,2)=xz; d.yz(:,2)=yz; d.surface=surface;
        end
        raw(ii)=struct('gap',gap,'J',J,'M',M);
    end
    save(fullfile(out,sprintf('lens_raw_%d.mat',div)),'raw','P','T','Q','F','B','bare','plan','planS')
    clear raw
end
d.theta=0:3:180;d.phi=0:4:360;d.angle=(-180:.5:180).';
fid=fopen(fullfile(out,'lens.json'),'w');fprintf(fid,'%s',jsonencode(d));fclose(fid);
end

function g=geo(P,T)
g.P=P; g.T=T; [R,j]=BuildListOfRWG(P,T); assert(isempty(j))
g.R=R; g.L=vecnorm(P(R(:,2),:)-P(R(:,4),:),2,2);
a=P(T(:,1),:); b=P(T(:,2),:); c=P(T(:,3),:);
g.rc=(a+b+c)/3; h=cross(b-a,c-a,2); g.A=vecnorm(h,2,2)/2;
g.N=h./(2*g.A);
assert(all(isfinite(P),'all')&&all(g.A>0)&&all(g.L>0)&&size(P,2)==3)
assert(all(abs(vecnorm(g.N,2,2)-1)<1e-10))
assert(all(R(:,1:4)>=1 & R(:,1:4)<=size(P,1),'all'))
assert(all(R(:,5:6)>=1 & R(:,5:6)<=size(T,1),'all'))
assert(isequal(sort(R(:,[1 2 4]),2),sort(T(R(:,5),:),2)))
assert(isequal(sort(R(:,[3 2 4]),2),sort(T(R(:,6),:),2)))
end

function [E,H]=react(g,S,O,k,eta,plan)
ix=[S O];assert(all(ix>0&ix<=numel(g.L)))
args={g.P.',uint32(g.T.'-1),g.rc.',g.N.',g.A.',uint32(g.R.'-1),g.L.',uint32(S(:)-1),uint32(O(:)-1)};
E=fm_EJ_fn(args{:},complex(k),complex(eta),plan);
if nargout>1,H=fm_HJ_fn(args{:},complex(k),plan);end
end

function [v,xz,yz,surface]=evaluate(g,J,M,k,eta,B,gap,div,res,plots)
% Three-point triangle quadrature. Integrate over the full sphere.
r=[]; q=[];R=g.R; nt=size(g.T,1);
for a=1:3
    x=(g.rc+g.P(g.T(:,a),:))/2;r=[r;x]; u=zeros(nt,6);
    for side=1:2
        t=R(:,4+side); rho=(3-2*side)*g.L/6.*(x(t,:)-g.P(R(:,2*side-1),:));
        u=u+sparse(t,1:numel(J),ones(numel(J),1),nt,numel(J))*[rho.*J rho.*M];
    end
    q=[q;u];
end
n=20;t=(1:n-1).'; h=t./sqrt(4*t.^2-1);
[O,z]=eig(diag(h,1)+diag(h,-1),'vector');
[u,p]=ndgrid(z,(0:47)*pi/24);
wt=repmat(2*O(1,:).'.^2,48,1)*pi/24;
s=sqrt(1-u(:).^2); dirs=[0 0 1;s.*cos(p(:)),s.*sin(p(:)),u(:)];
xz=[];yz=[];surface=[];
if plots
    a=(-180:.5:180).'; cut=[sind(a) 0*a cosd(a)];
    [th,ph]=ndgrid(0:3:180,0:4:360);
    dirs=[dirs;cut;cut(:,[2 1 3]);sind(th(:)).*cosd(ph(:)),sind(th(:)).*sind(ph(:)),cosd(th(:))];
end
U=zeros(size(dirs,1),1);
for i=1:128:numel(U)
    idx=i:min(i+127,numel(U)); a=dirs(idx,:);
    f=exp(1j*k*a*r.')*q;
    G=-1j*k/(4*pi)*(eta*(f(:,1:3)-a.*sum(a.*f(:,1:3),2))-cross(a,f(:,4:6),2));
    U(idx)=sum(abs(G).^2,2)/(2*eta);
end
N=numel(wt);rad=wt.'*U(2:N+1); D=4*pi*U/rad;
I=B.'*J(1:numel(B));
v=struct('gap',gap,'div',div,'rwg',numel(J),'gain',10*log10(D(1)),...
    'accepted',.5*real(I),'radiated',rad,'residual',res,'Zreal',real(1/I),'Zimag',imag(1/I));
if plots
    db=10*log10(max(D,1e-10)); idx=N+1+(1:721);
    xz=db(idx);yz=db(idx+721);surface=reshape(D(N+1444:end),size(th));
end
end

function [P,T]=sphere_mesh(radius,n)
a=(1+sqrt(5))/2;v=[0 1 a;0 1 -a;0 -1 a;0 -1 -a];
v=[v;v(:,[2 3 1]);v(:,[3 1 2])]; f=convhull(v); p=[];
for i=0:n
    for j=0:n-i
        p=[p;i*v(f(:,1),:)+j*v(f(:,2),:)+(n-i-j)*v(f(:,3),:)];
    end
end
p=unique(round(p,11),'rows'); P=radius*p./vecnorm(p,2,2);T=convhull(P);
a=P(T(:,1),:);b=P(T(:,2),:);c=P(T(:,3),:);
flip=sum(cross(b-a,c-a,2).*a,2)<0;T(flip,[2 3])=T(flip,[3 2]);
assert(size(T,1)==20*n^2)
end

function [P,T,R,L,B]=strip(nx,ny,lam)
[x,y]=ndgrid(linspace(-.25,.25,nx+1),linspace(-.005,.005,ny+1));
p=lam*[x(:),y(:),.25*ones(numel(x),1)]; t=zeros(2*nx*ny,3);
for j=1:ny
    for i=1:nx
        a=i+(nx+1)*(j-1); b=a+1; g=b+nx+1; h=g-1;
        if xor(i<=nx/2,j<=ny/2), pair=[a b h;b g h];else,pair=[a b g;a g h];end
        t(2*((j-1)*nx+i)-[1 0],:)=pair;
    end
end
[r,junction]=BuildListOfRWG(p,t); assert(isempty(junction))
l=vecnorm(p(r(:,2),:)-p(r(:,4),:),2,2);
feed=p(r(:,2),1)==0 & p(r(:,4),1)==0; assert(nnz(feed)==ny)
pol=sign(p(r(:,3),1)-p(r(:,1),1));
B=l.*feed.*pol; P=p; T=t; R=r; L=l;
end
