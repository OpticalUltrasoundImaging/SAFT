% Visualize circular PA SAFT geometry with unscaled, fractional delays.
% Run beside SAFT_param.mat. The effective aperture matches the single-frame
% workflow at its default cap, before delay scaling and sample rounding.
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
selectedDepths_mm = [6.5 8 10 12 14 14.75 15 15.25 16 17 18 19 20];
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
% Keep the geometric prediction separate from the saved reconstruction table.
geometryN = max(2,1+sum(accepted,2));
savedN = double(p.N_saft(:));
N_saft = max(2,savedN);
totalLines = 2*N_saft-1;
assert(abs(p.dr-dr)<1e-12 && size(p.time_delay,1)==numel(depth_mm), ...
    'Depth calibration differs from SAFT_param.mat.');
delaySamples = p.time_delay;
% Both first neighbors use the center sample across the original one-line band.
addedPair = savedN==1;
delaySamples(addedPair,1) = 0;
active = (1:size(delaySamples,2)) < N_saft;
delaySamples(~active) = NaN;
delay_ns = delaySamples*(1e9/fs);
fprintf('Minimum active lines: %d. Added first pair at %d depths.\n', ...
    min(totalLines),nnz(addedPair));
assert(all(selectedDepths_mm>=depth_mm(1) & selectedDepths_mm<=depth_mm(end)), ...
    'Select depths within the displayed geometry range.');
[~,idx] = min(abs(depth_mm-selectedDepths_mm(:).'),[],1);
disp(table(depth_mm(idx),radius_mm(idx),geometryN(idx),N_saft(idx),totalLines(idx),savedN(idx), ...
    'VariableNames',{'Depth_mm','Radius_mm','GeometryN','EffectiveN','TotalLines','SavedN'}));

% Keep the independent geometric prediction visible alongside the applied table.
geometryDelay = sign(depth_mm-f).*(distance-abs(depth_mm-f))/dr;
geometryDelay(addedPair,1) = 0;
geometryDelay(offset>=geometryN) = NaN;
geometry_ns = geometryDelay*(1e9/fs);
figGeometry = plotAperture(depth_mm,geometryN,N_saft,geometryN,geometry_ns,f,idx, ...
    'Circular PA SAFT | Geometric delays | Zero delay for added neighbors');
fig = plotAperture(depth_mm,geometryN,N_saft,N_saft,delay_ns,f,idx, ...
    'Circular PA SAFT | Single-frame delays before scaling | Zero delay for added neighbors');
exportgraphics(fig,fullfile(folder,'visualize_SAFT_geometry.png'),'Resolution',180);

function fig = plotAperture(depth_mm,geometryN,N_saft,counts,delay_ns,f,idx,plotTitle)
% Mirror the delays because left and right offsets share the same geometry.
m = max(counts)-1;
signedOffsets = -m:m;
profiles = [delay_ns(:,m:-1:1) zeros(size(depth_mm)) delay_ns(:,1:m)];
fig = figure('Color','w','Position',[50 50 1350 850]);
layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(layout,plotTitle);
blue = [0.05 0.32 0.61];
orange = [0.82 0.34 0.05];
ax = nexttile(layout);
stairs(depth_mm,N_saft,'Color',blue,'LineWidth',1.8);
hold on;
stairs(depth_mm,geometryN,'--','Color',orange,'LineWidth',1.2);
xline(f,':','Focus','HandleVisibility','off');
xlim(depth_mm([1 end])); grid on;
xlabel('Depth from transducer (mm)'); ylabel('N_{saft} (center + one side)');
title('Aperture versus depth');
legend('Single-frame aperture','Geometry with minimum','Location','northeast','Box','off');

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
        limit = max(counts(rows));
        xlim([-limit limit]);
        legend('Location','eastoutside','Box','off');
    end
    grid on;
    xlabel('A-line offset'); ylabel('Delay (ns)');
end
set(findall(fig,'Type','axes'),'FontName','Arial','FontSize',12,'Box','on');
end
