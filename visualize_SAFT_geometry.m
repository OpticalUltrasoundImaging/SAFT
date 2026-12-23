% Visualize circular PA SAFT geometry with unscaled, fractional delays.
% Run beside SAFT_param.mat. The saved aperture is shown for comparison.
folder = fileparts(mfilename('fullpath'));
data = load(fullfile(folder,'SAFT_param.mat'),'SAFT_param');
p = data.SAFT_param;

% Wire-phantom acquisition and transducer geometry (mm, seconds).
rp = 6.2;
f = 15;
diameter = 8.5;
c = 1500;
fs = 180e6;
nLines = 1000;
selectedDepths_mm = [6.5 8 10 12 14 15 16 17 18 19 20];
dr = 1000*c/fs;
halfAngle = asin(diameter/(2*f));

% Table row 1 is used at RF sample Nsz+1. The geometry starts at Nsz*dr.
rfSample = (p.Nsz+1:p.Nez)';
depth_mm = (rfSample-1)*dr;
radius_mm = rp + depth_mm;
offset = 1:ceil(nLines/4);
theta = offset*2*pi/nLines;

% Resolve the target position relative to each neighboring virtual focus.
% The center A-line is always included and has zero delay.
axial = (rp+f) - radius_mm*cos(theta);
lateral = radius_mm*sin(theta);
distance = hypot(axial,lateral);
inCone = atan2(lateral,abs(axial)) <= halfAngle;
accepted = inCone & (axial < 0 | distance <= f);
% Match the original loop, which stops at the first rejected neighbor.
accepted = logical(cumprod(accepted,2));
N_saft = 1 + sum(accepted,2);
totalLines = 2*N_saft - 1;
delaySamples = sign(depth_mm-f).*(distance-abs(depth_mm-f))/dr;
delaySamples(~accepted) = NaN; % Outside the aperture, distinct from zero delay
delay_ns = delaySamples*(1e9/fs);

% Compare to the original MAT file before the demo scales or rounds delays.
savedN = p.N_saft(:);
if isequal(size(delaySamples),size(p.time_delay)) && ...
        abs(p.dr-dr)<1e-12 && any(accepted(:))
    lookup = delaySamples;
    lookup(~accepted) = 0;
    fprintf('Max absolute difference from saved delay table: %.3g samples\n', ...
        max(abs(lookup(:)-p.time_delay(:))));
end
fprintf('Geometry N_saft: %d to %d. Saved N_saft: %d to %d.\n', ...
    min(N_saft),max(N_saft),min(savedN),max(savedN));
assert(all(selectedDepths_mm>=depth_mm(1) & selectedDepths_mm<=depth_mm(end)), ...
    'Select depths within the displayed geometry range.');
[~,idx] = min(abs(depth_mm-selectedDepths_mm(:).'),[],1);
disp(table(depth_mm(idx),radius_mm(idx),N_saft(idx),totalLines(idx),savedN(idx), ...
    'VariableNames',{'Depth_mm','Radius_mm','GeometryN','TotalLines','SavedN'}));

% Mirror the delays because left and right offsets share the same geometry.
m = max(N_saft)-1;
signedOffsets = -m:m;
profiles = [delay_ns(:,m:-1:1) zeros(size(depth_mm)) delay_ns(:,1:m)];
fig = figure('Color','w','Position',[50 50 1350 850]);
layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(layout,'Circular PA SAFT | Geometric aperture and unscaled time delays');
blue = [0.05 0.32 0.61];
orange = [0.82 0.34 0.05];
ax = nexttile(layout);
stairs(depth_mm,N_saft,'Color',blue,'LineWidth',1.8);
hold on;
stairs(depth_mm,savedN,'--','Color',orange,'LineWidth',1.6);
xline(f,':','Focus','HandleVisibility','off');
xlim(depth_mm([1 end])); grid on;
xlabel('Depth from transducer (mm)'); ylabel('N_{saft} (center + one side)');
title('Aperture versus depth');
legend('Geometry','Saved aperture','Location','northeast','Box','off');

ax = nexttile(layout);
im = imagesc(depth_mm,signedOffsets,profiles.');
im.AlphaData = isfinite(profiles.');
axis xy;
ax.Color = [0.92 0.93 0.95];
colormap(ax,parula(256));
cb = colorbar(ax); cb.Label.String = 'Delay (ns)';
xlabel('Depth from transducer (mm)'); ylabel('A-line offset');
title('Delay across the aperture');
xline(f,':k','Focus');

for side = 1:2
    ax = nexttile(layout);
    hold(ax,'on');
    if side==1
        rows = idx(depth_mm(idx)<=f);
        title('Before and at focus');
    else
        rows = idx(depth_mm(idx)>f);
        title('Beyond focus');
    end
    colors = lines(numel(rows));
    for k = 1:numel(rows)
        i = rows(k);
        plot(signedOffsets,profiles(i,:),'.-','Color',colors(k,:), ...
            'LineWidth',1.5,'MarkerSize',10,'DisplayName',sprintf('%.2f mm',depth_mm(i)));
    end
    if ~isempty(rows)
        limit = max(N_saft(rows));
        xlim([-limit limit]);
        legend('Location','eastoutside','Box','off');
    end
    grid on;
    xlabel('A-line offset'); ylabel('Delay (ns)');
end
set(findall(fig,'Type','axes'),'FontName','Arial','FontSize',12,'Box','on');
exportgraphics(fig,fullfile(folder,'visualize_SAFT_geometry.png'),'Resolution',180);
