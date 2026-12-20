function d=printed_fdtd(ems,out)
% openEMS, PEC sheets, balanced 50 ohm ports. Excite lower port only.
p=path; cleanup=onCleanup(@()path(p));addpath(fullfile(ems,'matlab'));
f=(.85:.025:1.15)*1e9;
for h=[2 1]
    folder=fullfile(out,sprintf('grid%d',h));
    assert(~isfolder(folder),'Use a fresh output directory')
    mkdir(folder)
    fd=InitFDTD('NrTS',35000,'EndCriteria',1e-6);
    fd=SetGaussExcite(fd,1e9,.55e9);
    fd=SetBoundaryCond(fd,repmat({'PML_8'},1,6));
    c=InitCSX();
    c=AddMaterial(c,'Board'); c=SetMaterialProperty(c,'Board','Epsilon',2.2);
    c=AddBox(c,'Board',1,[-72 -56 -6],[72 56 0]);
    c=AddMetal(c,'CopperPEC');
    for j=1:2
        y=72*j-108;
        c=AddBox(c,'CopperPEC',10,[-60 y-4 0],[-2 y+4 0]);
        c=AddBox(c,'CopperPEC',10,[2 y-4 0],[60 y+4 0]);
        [c,port{j}]=AddLumpedPort(c,5,j,50,[-2 y-4 0],[2 y+4 0],[1 0 0],j==1);
    end
    if h==2
        x=[0:2:72 75 79 85 93 103:10:263];
        y=[0:2:56 59 63 69 77 87:10:247];
        z=[0:2:6 9 13 19 27 37:10:207];
    else
        x=[0:1:6 7.5 9.5:2:51.5 53.5 55 56:1:64 65.5 67.5 70 72 75 79 85 93 103:10:263];
        y=[0:2:26 28 29.5 31:1:41 42.5 44:2:56 59 63 69 77 87:10:247];
        z=[0:1:7 8.5 10.5 13.5 18 24 32 42:10:212];
    end
    mesh.x=unique([-x x]); mesh.y=unique([-y y]); mesh.z=unique([-z z]);
    c=DefineRectGrid(c,.001,mesh);
    WriteOpenEMS(fullfile(folder,'printed.xml'),fd,c)
    RunOpenEMS(folder,'printed.xml','--numThreads=3');
    for j=1:2
        u=probe(fullfile(folder,port{j}.U_filename),f);
        i=probe(fullfile(folder,port{j}.I_filename),f);
        a(j,:)=(u+50*i)/2; b(j,:)=(u-50*i)/2;
    end
    s11=b(1,:)./a(1,:);
    s21=b(2,:)./a(1,:);
    dpass=max(abs(a(2,:)./a(1,:)));
    d=struct('mm',h,'grid',[numel(mesh.x) numel(mesh.y) numel(mesh.z)],...
        'GHz',f/1e9,'S11',[real(s11(:)),imag(s11(:))],'S21',[real(s21(:)),imag(s21(:))]);
    disp([f(:)/1e9 s11(:) s21(:)])
    d.passiveIncident=dpass;
    save(fullfile(folder,'port.mat'),'port','mesh','d','a','b')
    fid=fopen(fullfile(folder,'port.json'),'w');fprintf(fid,'%s',jsonencode(d));fclose(fid);
end
end

function u=probe(filename,f)
fid=fopen(filename,'r'); assert(fid>=0)
x=textscan(fid,'%f %f','CommentStyle','%');fclose(fid);
u=mean(diff(x{1}))*(x{2}.'*exp(-2i*pi*x{1}*f));
end
