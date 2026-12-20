function report = caesar_verify(mode)
%CAESAR_VERIFY Regression checks. Run CompileAll first. 'full' adds box and sphere.
if nargin==0, mode='quick'; end
mode=validatestring(mode,{'quick','full'});
root=fileparts(mfilename('fullpath'));
oldPath=path; oldDir=pwd; vis=get(groot,'DefaultFigureVisible');
previous=findall(groot,'Type','figure');
guard=onCleanup(@() restoreSession(oldDir,oldPath,vis,previous)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off')
cd(fullfile(root,'src','matlab','projects'))
addpath(fullfile(root,'src','c','mex'))
for name={'fm_EJ_fn','fm_HJ_fn','n_fm_EJ_fn','n_fm_HJ_fn','fm_fn','fm_n_fn','n_fm_fn'}
    expected=fullfile(root,'src','c','mex',[name{1} '.' mexext]);
    assert(strcmpi(which(name{1}),expected),'Missing or shadowed %s. Run CompileAll.',name{1})
end
report=struct('mode',mode,'matlab',version,'platform',computer);
report.dipole=checkDipole();
if strcmp(mode,'full')
    report.box=checkBox();
    report.sphere=checkSphere();
end
out=fullfile(root,'build');
if ~isfolder(out), mkdir(out); end
file=fullfile(out,[mode '.json']);
fid=fopen(file,'wt');
assert(fid>=0,'Cannot write verification record')
closer=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',jsonencode(report));
fprintf('CAESAR %s checks passed. Record in %s\n',mode,file)
end

function d=checkDipole()
Example1_dipole_antenna
residual=norm(Z*I-V)/norm(V);
flux=norm(Eo)^2/(2*real(eta));
aperture=Lambda^2*10^(MaxGain/10)/(4*pi);
powerError=abs(Pload-flux*aperture)/Pload;
assert(abs(Zant-(89.3257+41.1485i))<0.05,'Dipole impedance drift')
assert(abs(MaxGain-2.1835)<0.005,'Dipole gain drift')
assert(abs(Pload*1e6-15.693658)<0.02,'Matched load power drift')
assert(residual<1e-9 && powerError<1e-3,'Dipole residual or aperture check failed')
Largs={Nodes,Normals,Areas,RWGs,RWG_l,SourceRWGsC,ObservationRWGsC};
gram=fm_fn(Largs{:});
crossed=n_fm_fn(Largs{:});
opposite=fm_n_fn(Largs{:});
assert(norm(gram-gram.','fro')<1e-10*norm(gram,'fro'),'Gram symmetry')
assert(norm(crossed+opposite,'fro')<1e-10*norm(gram,'fro'),'Crossed overlap sign')
probe=n_fm_EJ_fn(Nodes,Tris,Tri_rc,Normals,Areas,RWGs,RWG_l,...
    SourceRWGsC,ObservationRWGsC,k,eta,IntegrationPlan);
assert(isequal(size(probe),size(Z)) && all(isfinite(probe(:))),'Crossed E smoke')
d=struct('ohm',[real(Zant) imag(Zant)],'gain_dBi',MaxGain,'load_uW',1e6*Pload,...
    'residual',residual,'apertureRelativeError',powerError,'gainCut_dBi',Gain(:).');
end

function b=checkBox()
Example3_EFIE_MFIE_CFIE_PEC_test
assert(all(InteriorError<[0.005 0.012 0.006]),'Box interior field regression')
b=struct('relativeRMS',InteriorError);
end

function d=checkSphere()
Example2_scattering_from_dielectric_sphere
assert(ErrE<0.015 && ErrH<0.015,'Axial Mie regression')
d=struct('relativeL2',[ErrE ErrH],'zLambda',z.'/Lambda,...
    'Ex',abs(E(:,1)).','mieEx',abs(E_MIE(:,1)).','radiusLambda',R/Lambda);
end

function restoreSession(folder,paths,visible,previous)
set(groot,'DefaultFigureVisible',visible)
delete(setdiff(findall(groot,'Type','figure'),previous))
cd(folder)
path(paths)
end
