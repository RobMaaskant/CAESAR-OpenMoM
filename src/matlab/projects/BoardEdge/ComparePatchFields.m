function [fig, summary, profile] = ComparePatchFields(D)
% Compare peak phasor currents at 1 W accepted power and total gain in dBi.
names = {'HFSS','CAESAR','openEMS'};
col = [0.07 0.18 0.30; 0.00 0.49 0.40; 0.75 0.29 0.09; 0.48 0.43 0.60];
style = {'-o','-s','-d',':^'};
x = D.x; y = D.y; theta = D.theta;
[yy,~,row] = unique(y);
mag = squeeze(vecnorm(D.J,2,2));
iy = zeros(numel(yy),3);
for m = 1:3
    % Integrate the complex longitudinal sheet current before taking abs.
    iy(:,m) = abs(accumarray(row,D.J(:,2,m)))*0.2e-3;
end
profile = [yy iy];
mid = mean(iy(abs(yy)<0.11,:),1);
broad = squeeze(D.G(theta==0,1,:));
back = squeeze(D.G(theta==180,1,:));
bw = zeros(3,2);
for m = 1:3
    for p = 1:2
        g = D.G(:,p,m);
        peak = max(g(abs(theta)<90));
        v = g-peak+3;
        a = find(v<0 & theta<0,1,'last');
        b = find(v<0 & theta>0,1);
        bw(m,p) = interp1(v(b-1:b),theta(b-1:b),0) ...
                - interp1(v(a:a+1),theta(a:a+1),0);
    end
end
summary = table(names.',broad,broad-back,bw(:,1),bw(:,2),mid.', ...
    'VariableNames',{'Solver','Broadside_dBi','FrontBack_dB','Hwidth_deg','Ewidth_deg','Center_A'});

%% Input impedance
fig(1) = figure('Color','w','Name','Feed impedance','Position',[40 60 1120 460]);
t = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
title(t,'Flush microstrip feed  |  Input impedance','FontSize',16)
subtitle(t,'Same feed plane, no de-embedding. Both CAESAR readouts use the same solved currents.')
fn = {@real,@imag};
head = {'Resistance (ohm)','Reactance (ohm)'};
for p = 1:2
    nexttile
    hold on
    fun = fn{p};
    for m = 1:4
        plot(D.freq,fun(D.Z(:,m)),style{m},'Color',col(m,:), ...
             'MarkerFaceColor','w','LineWidth',1.8)
    end
    if p==1
        legend('HFSS','CAESAR reaction','openEMS','CAESAR current jump',...
               'Location','northwest','Box','off')
    else
        yline(0,':')
    end
    title(head{p})
    xlim([4.75 4.875])
    xticks(4.75:0.025:4.875)
    xlabel('Frequency (GHz)')
    grid on
end

%% Principal-plane cuts
fig(2) = figure('Color','w','Name','Gain','Position',[40 60 1120 485]);
t = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
title(t,'Total gain at 4.815 GHz','FontSize',16)
subtitle(t,'Broadside is +z at 0 degrees. Gain uses accepted power and excludes mismatch.')
cuts = {'H-plane  /  xz','E-plane  /  yz'};
for p = 1:2
    nexttile
    hold on
    for m = 1:3
        plot(theta,D.G(:,p,m),style{m},'MarkerIndices',1+5*m:30:361, ...
             'MarkerSize',5,'Color',col(m,:),'MarkerFaceColor','w','LineWidth',1.6)
    end
    title(cuts{p})
    xlabel('Signed angle from broadside (degrees)')
    ylabel('Total gain (dBi)')
    xlim([-180 180])
    xticks(-180:60:180)
    ylim([-35 10])
    grid on
    if p==1, legend(names,'Box','off','Location','south'); end
end

%% Sheet current on the upper metal
fig(3) = figure('Color','w','Name','Sheet current','Position',[40 50 1080 800]);
t = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(t,'Patch and feed current at 4.815 GHz','FontSize',16)
subtitle(t,'Peak phasors scaled to 1 W accepted power. The three maps share a logarithmic scale.')
[xx,~,column] = unique(x);
for m = 1:3
    nexttile
    field = accumarray([row column],mag(:,m),[],@mean,NaN);
    imagesc(xx,yy,20*log10(max(field,1)),'AlphaData',isfinite(field))
    axis xy equal tight
    colormap(parula(256))
    clim([0 48])
    xticks([-12 0 12])
    xlabel('x (mm)')
    ylabel('y (mm)')
    title(names{m})
    if m==3
        c = colorbar;
        c.Label.String = '|J| (dB re 1 A/m)';
    end
end
nexttile([1 3])
hold on
for m = 1:3
    plot(yy,iy(:,m),style{m},'MarkerIndices',3*m:15:numel(yy), ...
         'MarkerFaceColor','w','Color',col(m,:),'LineWidth',1.7)
end
xline(-9.65,':','Line to patch','HandleVisibility','off')
title('Magnitude of the width integral of complex J_y')
xlabel('Longitudinal position y (mm)')
ylabel('Current (A)')
xlim([-23 9.65])
grid on
legend(names,'Location','northwest','Box','off')
for j = 1:3
    set(findall(fig(j),'Type','axes'),'FontSize',11,'GridAlpha',0.15)
end
end
