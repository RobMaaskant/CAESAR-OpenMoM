function J = SampleCurrent(R,x,y)
% Evaluate the linear RWG expansion on the top metal at the probe points.
[nodes,~,loc] = unique(R.faces(:));
T = triangulation(reshape(loc,size(R.faces)),R.nodes(nodes,1:2)*1000);
idx = pointLocation(T,[x y]);
assert(all(isfinite(idx)))
b = R.RWG;
J = zeros(numel(x),2);
for side = 1:2
    t = b(:,4+side);
    p = R.nodes(b(:,2*side-1),1:2);
    a = (3-2*side)*R.ell.*R.Jmetal./(2*R.A(t));
    q = R.patch(idx);
    for n = 1:2
        w = accumarray(t,a,[size(R.tri,1) 1]);
        u = accumarray(t,a.*p(:,n),[size(R.tri,1) 1]);
        coord = [x y]*1e-3;
        J(:,n) = J(:,n)+w(q).*coord(:,n)-u(q);
    end
end
J = J/sqrt(R.Pin);
end
