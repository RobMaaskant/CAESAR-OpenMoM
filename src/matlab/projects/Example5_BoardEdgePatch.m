%% Example 5 - Flush microstrip feed at an air-dielectric interface
% Advanced example. The port formulation is under investigation.
% 'reference' plots the supplied results immediately.
% 'single' repeats the 4.815 GHz CAESAR solve and keeps the other samples.
% 'sweep' repeats all five CAESAR solves. Both options require the MEX files.
RunMode = 'reference';

folder = fullfile(fileparts(mfilename('fullpath')), 'BoardEdge');
addpath(folder)
D = load(fullfile(folder, 'Reference.mat'));
k = find(D.freq == 4.815);
switch RunMode
    case 'reference'
        fprintf('Using saved CAESAR, HFSS and openEMS solutions.\n')
    case {'single','sweep'}
        ix = k;
        if strcmp(RunMode, 'sweep')
            ix = 1:numel(D.freq);
        end
        R = SolveFlushPatch(D.freq(ix), 3);
        fprintf('Maximum change from saved Zin = %.4g ohm\n', ...
                max(abs(R.Zin - D.Z(ix,2))))
        D.Z(ix,2) = R.Zin;
        D.Z(ix,4) = R.Zjump;
        D.G(:,:,2) = R.gain;
        D.J(:,:,2) = SampleCurrent(R, D.x, D.y);
    otherwise
        error('Choose reference, single or sweep.')
end

%% Feed impedance and radiation
% The CAESAR pattern and current use the full-reaction accepted power.
% Column 4 gives a second impedance readout from the same CAESAR fields.
[Figures, Summary, CurrentProfile] = ComparePatchFields(D);
disp(Summary)
disp(table(D.freq,D.Z(:,1),D.Z(:,2),D.Z(:,3),D.Z(:,4), ...
    'VariableNames',{'GHz','HFSS','Reaction','openEMS','CurrentJump'}))

