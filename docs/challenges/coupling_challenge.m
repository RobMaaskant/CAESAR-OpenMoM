function d=coupling_challenge(root,out)
% Two identical, parallel, center-fed strips. No ground or material loss.
old=pwd; paths=path; vis=get(groot,'DefaultFigureVisible'); figs=findall(groot,'Type','figure');
guard=onCleanup(@() restoreState(old,paths,vis,figs)); %#ok<NASGU>
set(groot,'DefaultFigureVisible','off')
cd(fullfile(root,'src','matlab','projects'))
Example1_dipole_antenna
d.matlab=version;d.platform=computer;
d.spacing=[.05 .075 .10 .125 .15 .175 .20 .225 .25 .30 .35 .40 .45 .5 .6 .7 .8 .9 1];
d.N=2*size(Z,1);
d.frequency=Const.Freq;
d.residual=0; d.symmetry=0; d.passivity=0;d.reciprocity=0;
d.modeError=0;d.minResistance=Inf;
ids=uint32(0:d.N-1).';
T=[Tris,Tris+uint32(size(Nodes,2))];
B=[RWGs,RWGs+uint32([repmat(size(Nodes,2),4,1);repmat(size(Tris,2),2,1)])];
ports=kron(eye(2),V);
Q=[1 1;1 -1]/sqrt(2);
for j=1:numel(d.spacing)
    shift=[0;Lambda*d.spacing(j);0];
    % Reflect the second mesh including its feed diagonal about the midplane.
    mirror=[1;-1;1];
    geo={[Nodes,Nodes.*mirror+shift],T,[Tri_rc,Tri_rc.*mirror+shift],[Normals -Normals.*mirror],...
        [Areas Areas],[B],[RWG_l RWG_l],ids,ids};
    A=-fm_EJ_fn(geo{:},k,eta,IntegrationPlan);
    currents=A\ports;
    Y=ports.'*currents;
    P=Y\eye(2);
    S=(P-50*eye(2))/(P+50*eye(2));
    modes=Q.'*P*Q;
    d.residual=max(d.residual,norm(A*currents-ports,'fro')/norm(ports,'fro'));
    d.symmetry=max(d.symmetry,abs(P(1,1)-P(2,2))/norm(P,'fro'));
    d.reciprocity=max(d.reciprocity,norm(P-P.','fro')/norm(P,'fro'));
    d.passivity=max(d.passivity,norm(S,2));
    d.minResistance=min(d.minResistance,min(eig((P+P')/2)));
    d.modeError=max(d.modeError,norm(modes-diag(diag(modes)),'fro')/norm(P,'fro'));
    d.R(j,:)=[real(P(1,:)),real(diag(modes)).'];
    d.X(j,:)=[imag(P(1,:)),imag(diag(modes)).'];
    d.SdB(j,:)=20*log10(abs(S(1,:)));
    if abs(d.spacing(j)-.25)<1e-10
        d.planChange=0;
        Af=-fm_EJ_fn(geo{:},k,eta,[Inf 64 64 3]);
        Pf=(ports.'*(Af\ports))\eye(2);
        d.planChange=norm(P-Pf,'fro')/norm(Pf,'fro');
        d.powerError=zeros(1,2);
        [az,pol]=ndgrid(0:5:355,0:5:180);
        dir=[cosd(az(:)).*sind(pol(:)),sind(az(:)).*sind(pol(:)),cosd(pol(:))];
        for m=1:2
            coeff=currents*Q(:,m);power=.5*real(Q(:,m)'*Y*Q(:,m));
            fields=zeros(size(dir));
            for element=1:2
                ix=(element-1)*numel(V)+(1:numel(V));
                orientation=mirror.'.^(element-1);
                F0=NearField_MoMEngine(Const,Geom,Mesh,RWGIndices,coeff(ix),'J',...
                    (r*dir-(element-1)*shift.').*orientation,'E',1,k);
                fields=fields+F0.E.*orientation;
            end
            U0=reshape(sum(abs(r*fields).^2,2)/(2*real(eta)),size(az));
            d.powerError(m)=abs(sum(U0.*sind(pol),'all')*(pi/36)^2/power-1);
            d.gain(:,m)=10*log10(max(U0(:,19)*4*pi/power,1e-12));
        end
    end
end
disp(rmfield(d,{'spacing','R','X','gain','SdB'}))
assert(d.residual<1e-8 && d.symmetry<1e-6 && d.reciprocity<.005 && d.modeError<.005)
assert(d.passivity<1+1e-7 && d.minResistance>0 && max(d.powerError)<.02 && d.planChange<.02)
if ~isfolder(out),mkdir(out);end
fid=fopen(fullfile(out,'coupling.json'),'w');assert(fid>0)
fprintf(fid,'%s',jsonencode(d));fclose(fid);
end
function restoreState(old,paths,vis,figs)
set(groot,'DefaultFigureVisible',vis);delete(setdiff(findall(groot,'Type','figure'),figs));cd(old);path(paths)
end
