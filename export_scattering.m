function export_scattering()
%EXPORT_SCATTERING CFIE scattered field over a sphere around the PEC box.
root=fileparts(mfilename('fullpath'));
old=pwd; paths=path; vis=get(groot,'DefaultFigureVisible');
figs=findall(groot,'Type','figure');
guard=onCleanup(@() restoreRun(old,paths,vis,figs)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off')
cd(fullfile(root,'src','matlab','projects'))
Example3_EFIE_MFIE_CFIE_PEC_test
assert(InteriorError(3)<.006)
[phi,theta]=ndgrid(0:5:355,0:5:180);
dir=[cosd(phi(:)).*sind(theta(:)),sind(phi(:)).*sind(theta(:)),cosd(theta(:))];
% The incident field is 1 V/m peak. Compute radiation from electric
% currents using centroid quadrature and compare with finite-range probes.
q=Mesh.rc/Lambda;
K=J(:,:,3).*Mesh.A(:);
A=exp(2i*pi*(dir*q.'))*K;
F=-1i*k*eta/(4*pi)*(A-dir.*sum(A.*dir,2));
sigma=4*pi*sum(abs(F).^2,2);
assert(all(isfinite(sigma)) && max(sigma)>0)
ix=1:83:size(dir,1);
r=200*Lambda;
test=NearField_MoMEngine(Const,Geom,Mesh,1:NoOfRWGs,I_CFIE,'J',r*dir(ix,:),'E',1,k);
direct=r*vecnorm(test.E,2,2);
rel=norm(direct-vecnorm(F(ix,:),2,2))/norm(direct);
fprintf('Scattering magnitude check with %d probes, relative L2 %.6g\n',numel(ix),rel)
assert(rel<.03,'Review angular sampling and quadrature')
d=struct('sigma_m2',reshape(sigma,size(phi)),'relativeL2',rel,'probes',numel(ix));
fid=fopen(fullfile(root,'docs','scattering.js'),'wt');
assert(fid>=0)
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'window.scattering=%s;\n',jsonencode(d));
end
function restoreRun(old,paths,vis,figs)
set(groot,'DefaultFigureVisible',vis)
delete(setdiff(findall(groot,'Type','figure'),figs))
cd(old)
path(paths)
end
