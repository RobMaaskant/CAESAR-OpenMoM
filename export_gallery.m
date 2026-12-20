function export_gallery()
%EXPORT_GALLERY Run the three examples and export samples for the offline viewer.
root=fileparts(mfilename('fullpath'));
old=pwd; paths=path; vis=get(groot,'DefaultFigureVisible');
figs=findall(groot,'Type','figure');
guard=onCleanup(@() restoreGallery(old,paths,vis,figs)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off')
cd(fullfile(root,'src','matlab','projects'))
gallery.dipole=stripView();
gallery.box=boxViewData();
data=load(fullfile('BoardEdge','Reference.mat'));
gallery.patch=struct('degrees',data.theta(:).','gain',data.G,'freq',data.freq(:).',...
 'resistance',real(data.Z),'reactance',imag(data.Z));
gallery.sphere=sphereView();
fid=fopen(fullfile(root,'docs','gallery.js'),'wt');
assert(fid>=0)
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'window.gallery=%s;\n',jsonencode(gallery));
end

function d=stripView()
Example1_dipole_antenna
d=surfaceData(Geom,Mesh,Lambda,J);
[az,el]=ndgrid(0:5:355,0:5:180);
dir=[cosd(az(:)).*sind(el(:)),sind(az(:)).*sind(el(:)),cosd(el(:))];
F=NearField_MoMEngine(Const,Geom,Mesh,RWGIndices,I,'J',r*dir,'E',1,k);
pat=reshape(sum(abs(F.E*r).^2,2)/(2*real(eta)*Uiso),size(az));
assert(max(abs(pat(:,19)-10.^(Gain(1:5:356)/10)))<1e-5)
w=sind(el)*pi^2/36/36;
d.integratedGain=sum(w.*pat,'all')/(4*pi);
disp(d.integratedGain)
assert(abs(d.integratedGain-1)<0.02)
d.pattern=round(pat,7);
end

function d=boxViewData()
Example3_EFIE_MFIE_CFIE_PEC_test
d=surfaceData(Geom,Mesh,Lambda,J(:,:,3));
d.methods=round(Current,4);
end

function d=sphereView()
Example2_scattering_from_dielectric_sphere
assert(ErrE<.015 && ErrH<.015)
d=surfaceData(Geom,Mesh,Lambda,J_rc);
d.mie=round(20*log10(max(vecnorm(J_MIE_rc,2,2),1e-14)),4);
end

function d=surfaceData(Geom,Mesh,Lambda,j)
d.vertices=round(Geom.Nodes/Lambda,7);
d.faces=Mesh.tri-1;
d.current=round(20*log10(max(vecnorm(j,2,2),1e-14)),4);
d.re=round(real(j),9);
d.im=round(imag(j),9);
end

function restoreGallery(old,paths,vis,figs)
set(groot,'DefaultFigureVisible',vis)
delete(setdiff(findall(groot,'Type','figure'),figs))
cd(old)
path(paths)
end
