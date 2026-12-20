function result=verify_reactions()
%VERIFY_REACTIONS Independent integration of fields for disjoint supports.
% No production triangle rule, subtraction or analytical moment is reused.
old=path;
cleanup=onCleanup(@() path(old)); %#ok<NASGU>
addpath(fullfile(fileparts(mfilename('fullpath')),'src','c','mex'))
v=[0 1.2 .08 1.03; 0 .03 .87 1.12; 0 0 0 0];
nodes=[v,v+[.23;.17;2.1]];
nodes(3,8)=nodes(3,8)+.29;
tri=uint32([0 1;1 3;2 2]);
tris=[tri,tri+4];
rwg=uint32([0 4;1 5;3 7;2 6;0 2;1 3]);
ell=vecnorm(nodes(:,[2 6])-nodes(:,[3 7]));
[n,a,c]=geometry(nodes,tris);
geo={nodes,tris,c,n,a,rwg,ell,uint32(1),uint32(0)};
k=1.3-.2i;eta=2.1+.05i;plan=[Inf 64 64 3];
raw=[fm_EJ_fn(geo{:},k,eta,plan),fm_HJ_fn(geo{:},k,plan),...
    n_fm_EJ_fn(geo{:},k,eta,plan),n_fm_HJ_fn(geo{:},k,plan)];
coarse=direct(10,nodes,tris,n,a,rwg,ell,k,eta);
fine=direct(16,nodes,tris,n,a,rwg,ell,k,eta);
result.refinement=abs(coarse-fine)./abs(fine);
result.relative=abs(raw-fine)./abs(fine);
disp(result)
assert(max(result.refinement)<1e-8,'Reference refinement failed')
assert(max(result.relative)<1e-8,'Separated reactions differ from direct fields')
% Three independent degree-two facet midpoints integrate the local products.
% Two RWGs share a face so the crossed overlap is nontrivial.
v=[0 1 0 0;0 0 1 0;0 0 0 1];
t=uint32([0 0 0;1 3 2;2 1 3]);
b=uint32([2 1;0 0;3 3;1 2;0 0;1 2]);
[n,a,~]=geometry(v,t);
ids=uint32([0 1]);args={v,n,a,b,[1 1],ids,ids};
m=fm_fn(args{:});c1=n_fm_fn(args{:});c2=fm_n_fn(args{:});
ref=zeros(2);rot=zeros(2);
for j=1:3
    x=v(:,double(t(:,j))+1);
    mid=(x+x(:,[2 3 1]))/2;
    for h=1:3
        f=zeros(3,2);
        for col=1:2
            side=find(double(b(5:6,col))+1==j);
            if isempty(side),continue,end
            p=v(:,double(b(2*side-1,col))+1);
            f(:,col)=(-1)^(side-1)*(mid(:,h)-p)/(2*a(j));
        end
        ref=ref+a(j)/3*(f.'*f);
        rot=rot+a(j)/3*(cross(repmat(n(:,j),1,2),f).'*f);
    end
end
result.local=max([norm(m-ref,'fro'),norm(c1-rot,'fro'),norm(c2+rot,'fro')]);
assert(norm(rot,'fro')>0 && result.local<1e-12,'Overlap rule or rotation sign')
fprintf('Seven reactions passed. Maximum absolute Gram error %.3g\n',result.local)
end

function [n,a,c]=geometry(v,t)
x=v(:,double(t(1,:))+1);y=v(:,double(t(2,:))+1);z=v(:,double(t(3,:))+1);
w=cross(y-x,z-x,1);a=vecnorm(w)/2;n=w./(2*a);c=(x+y+z)/3;
end

function out=direct(order,nodes,tris,n,a,b,ell,k,eta)
% Gauss-Legendre on [0,1]^2 mapped to a triangle with Jacobian 2 A u.
i=1:order-1;off=i./sqrt(4*i.^2-1);
[V,D]=eig(diag(off,1)+diag(off,-1));
x=(diag(D)+1)/2;w=V(1,:).^2;
[u,v]=ndgrid(x,x);weights=(w.'*w).*u;
B=[1-u(:),u(:).*(1-v(:)),u(:).*v(:)].';
out=zeros(1,4);
for m=1:2
    points=nodes(:,double(tris(:,m))+1)*B;
    test=(-1)^(m-1)*ell(1)/(2*a(m))*(points-nodes(:,double(b(2*m-1,1))+1));
    for s=3:4
        src=nodes(:,double(tris(:,s))+1)*B;
        div=(-1)^(s-3)*ell(2)/a(s);
        f=div/2*(src-nodes(:,double(b(2*(s-2)-1,2))+1));
        for h=1:numel(u)
            d=points(:,h)-src;R=vecnorm(d);G=exp(-1i*k*R)./(4*pi*R);
            grad=d.*(-(1i*k+1./R).*G./R);
            E=-1i*eta*(k*f.*G+grad*(div/k));
            H=cross(grad,f,1);
            fields=[E*weights(:),H*weights(:)];
            rows=[test(:,h),cross(n(:,m),test(:,h))].'*fields;
            out=out+4*a(m)*a(s)*weights(h)*reshape(rows.',1,4);
        end
    end
end
end
