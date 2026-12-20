function r=verify_receiver()
%VERIFY_RECEIVER First prompt exercise using the original dipole model.
root=fileparts(mfilename('fullpath'));
old=pwd; paths=path; vis=get(groot,'DefaultFigureVisible');
figs=findall(groot,'Type','figure');
guard=onCleanup(@() restoreRun(old,paths,vis,figs)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off')
cd(fullfile(root,'src','matlab','projects'))
Example1_dipole_antenna
ZL=50;
power=.5*ZL*abs(Var/(Zant+ZL))^2;
ratio=4*real(Zant)*ZL/abs(Zant+ZL)^2;
aperture=Lambda^2*10^(MaxGain/10)/(4*pi);
reference=norm(Eo)^2/(2*real(eta))*aperture;
assert(abs(power/Pload-ratio)<1e-10 && ratio<=1 && ratio>0)
assert(abs(Pload/reference-1)<1e-3)
r=struct('matched_uW',1e6*Pload,'load50_uW',1e6*power,'efficiency',ratio);
disp(r)
end
function restoreRun(old,paths,vis,figs)
set(groot,'DefaultFigureVisible',vis)
delete(setdiff(findall(groot,'Type','figure'),figs))
cd(old)
path(paths)
end
