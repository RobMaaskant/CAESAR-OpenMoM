function d=array_challenge(root,out)
% Five PEC strips above PEC. Peak exp(+jwt) delta gaps at x=0.
% Run array_challenge(root,pwd) from an isolated output directory.
saved=path; cleanup=onCleanup(@()path(saved));
addpath(genpath(fullfile(root,'src','matlab','functions')),fullfile(root,'src','c','mex'));
assert(strcmpi(which('fm_EJ_fn'),fullfile(root,'src','c','mex',['fm_EJ_fn.' mexext])))
if ~isfolder(out), mkdir(out); end
c=LoadConstants; lam=c.c0/1e9; eta=c.Eta0;
cases=[30 2 0;50 2 0;50 2 1;80 2 1;80 4 1];
for ii=1:size(cases,1)
    nx=cases(ii,1); ny=cases(ii,2); fine=cases(ii,3);
    plan=[.01*lam 7 7 3;.3*lam 7 7 2;.4*lam 3 3 1;Inf 3 7 0];
    if fine, plan(3:4,2:3)=7; end
    [P,T,R,L,B]=strips(nx,ny,lam);
    n=size(R,1); nt=size(T,1);
    % Physical tests only. Image has identical horizontal basis and -J.
    Q=[P;P.*[1 1 -1]]; F=[T;T+size(P,1)];
    U=[R;R+[size(P,1)*ones(1,4) nt nt]];
    [a,b,g]=vertices(Q,F);
    h=cross(b-a,g-a,2); A=h(:,3)/2;
    assert(all(A>0)&&all(h(:,1:2)==0,'all')&&all(isfinite(Q),'all'))
    assert(all(U(:,1:4)>=1 & U(:,1:4)<=size(Q,1),'all'))
    assert(all(U(:,5:6)>=1 & U(:,5:6)<=size(F,1),'all'))
    assert(isequal(sort(U(:,[1 2 4]),2),sort(F(U(:,5),:),2)))
    assert(isequal(sort(U(:,[3 2 4]),2),sort(F(U(:,6),:),2)))
    assert(all(isfinite(L)&L>0)&&size(U,1)==2*n&&size(Q,2)==3)
    E=fm_EJ_fn(Q.',uint32(F.'-1),((a+b+g)/3).',repmat([0;0;1],1,2*nt),A.',...
       uint32(U.'-1),[L;L].',uint32((0:2*n-1).'),uint32((0:n-1).'),...
       complex(2*pi/lam),complex(eta),plan);
    assert(isequal(size(E),[n 2*n])&&all(isfinite(E),'all'))
    Z=E(:,n+1:end)-E(:,1:n); clear E
    C=Z\B; Y=B.'*C; W=(Y+Y')/4;
    assert(min(eig(W))>0)
    % Integrated current moment is exact at zenith (constant phase).
    M=(P(R(:,3),:)-P(R(:,1),:)).'*(L.*C)/3;
    D=-eta/lam*M(1:2,:); H=2*pi/eta*(D'*D);
    [V0,e]=eig(H,W,'vector'); [top,id]=max(real(e));
    V=[V0(:,id),ones(5,1),Y\ones(5,1)];
    V=V./sqrt(real(diag(V'*W*V))).';
    V=V.*exp(-1j*angle(V(3,:)));
    I=Y*V; power=.5*real(conj(V).*I);
    gain=10*log10(2*pi/eta*sum(abs(D*V).^2,1));
    history(ii)=struct('nx',nx,'ny',ny,'fine',fine,'rwg',n,'gain',gain,...
       'residual',norm(Z*C-B,'fro')/norm(B,'fro'),'reciprocity',norm(Y-Y.','fro')/norm(Y,'fro'),...
       'centerZ',1/Y(3,3));
    disp(history(ii)); clear Z
end
% Radiation integral by three-point quadrature of linear RWGs.
[a,b,g]=vertices(P,T); J=C*V;
r=[]; jx=[]; jy=[];
for t=1:3
    x=(a+b+g)/6+a/2; r=[r;x];
    for dim=1:2
        q=zeros(nt,3);
        for side=1:2
            idx=R(:,4+side); free=R(:,2*side-1);
            q=q+sparse(idx,1:n,ones(n,1),nt,n)*...
                ((-1)^(side+1)*L/6.*(x(idx,dim)-P(free,dim)).*J);
        end
        if dim==1,jx=[jx;q];else,jy=[jy;q];end
    end
    old=a;a=b;b=g;g=old;
end
% Gauss-Legendre on cos(theta), periodic trapezoid on azimuth.
m=24; t=(1:m-1).'; h=t./sqrt(4*t.^2-1);
[O,z]=eig(diag(h,1)+diag(h,-1),'vector');
[u,p]=ndgrid((1+z)/2,(0:95)*pi/48);
wt=repmat(O(1,:).'.^2,96,1)*pi/48;
s=sqrt(1-u(:).^2); dirs=[s.*cos(p(:)),s.*sin(p(:)),u(:)];
ang=(-90:.5:90).'; zero=0*ang;
xz=[sind(ang),zero,cosd(ang)]; yz=xz(:,[2 1 3]);
G=pattern([dirs;xz;yz],r,jx,jy,lam,eta);
N=numel(wt); rad=wt.'*G(1:N,:)/(4*pi);
% Independent sinusoidal wires, ideal image and radiation Gram matrix.
f=cos(pi/2*dirs(:,1))./sqrt(1-dirs(:,1).^2).*2.*sin(pi/2*dirs(:,3));
S=f.*exp(1j*pi*dirs(:,2)*(-2:2)); gram=S'*(wt.*S)/(4*pi);
w=gram\ones(5,1); w=w/w(3);
% Image factor is two in amplitude at zenith, hence four in intensity.
d.wireGain=10*log10(4*[abs(sum(w))^2/real(w'*gram*w),25/real(sum(gram,'all'))]);
d.wireWeights=real(w);
d.theta=0:3:90; d.phi=0:4:360;
[th,ph]=ndgrid(d.theta,d.phi);
d.surface=reshape(pattern([sind(th(:)).*cosd(ph(:)),sind(th(:)).*sind(ph(:)),cosd(th(:))],...
    r,jx(:,1),jy(:,1),lam,eta),size(th));
d.matlab=version; d.model='OpenMoM EFIE, PEC images, transverse center gap';
compiler=mex.getCompilerConfigurations('C','Selected');
if ~isempty(compiler),d.compiler=[compiler.Name ' ' compiler.Version];end
d.lambda=lam; d.eta=eta; d.gain=gain; d.accepted=sum(power); d.radiated=rad;
d.portPower=power; d.Vabs=abs(V); d.Vdeg=angle(V)*180/pi;
d.Iabs=abs(I); d.Ideg=angle(I)*180/pi; d.Zreal=real(inv(Y)); d.Zimag=imag(inv(Y));
d.angle=ang; d.xz=10*log10(max(G(N+(1:numel(ang)),:),1e-10));
d.yz=10*log10(max(G(N+numel(ang)+ (1:numel(ang)),:),1e-10));
d.eigenGain=10*log10(top); d.powerMinEigenvalue=min(eig(W));
for ii=1:numel(history)
    history(ii).Zimag=imag(history(ii).centerZ); history(ii).centerZ=real(history(ii).centerZ);
end
d.convergence=history;
save(fullfile(out,'array_raw.mat'),'P','T','R','L','B','C','Y','V','I','plan','d')
fid=fopen(fullfile(out,'array.json'),'w');fprintf(fid,'%s',jsonencode(d));fclose(fid);
disp(d)
end

function [a,b,g]=vertices(P,T)
a=P(T(:,1),:); b=P(T(:,2),:); g=P(T(:,3),:);
end

function [P,T,R,L,B]=strips(nx,ny,lam)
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
B=kron(eye(5),l.*feed.*pol);
P=[];T=[];R=[];L=repmat(l,5,1);
for m=0:4
    R=[R;r+[size(P,1)*ones(1,4) size(T,1)*ones(1,2)]];
    T=[T;t+size(P,1)];
    P=[P;p+[0,(m-2)*lam/2,0]];
end
end

function G=pattern(d,r,jx,jy,lam,eta)
G=zeros(size(d,1),size(jx,2));
for i=1:100:size(d,1)
    idx=i:min(i+99,size(d,1)); a=d(idx,:);
    phase=exp(2i*pi/lam*a(:,1:2)*r(:,1:2).');
    X=phase*jx; Y=phase*jy;
    G(idx,:)=2*pi*eta/lam^2*sind(90*a(:,3)).^2.*...
        (abs(X).^2+abs(Y).^2-abs(a(:,1).*X+a(:,2).*Y).^2);
end
end
