function [V,fig] = visualize_SAFT_peak50(depth_mm,savePNG)
%VISUALIZE_SAFT_PEAK50 Inspect the reusable PA_SAFT calibration and wire RF.
%   visualize_SAFT_peak50                   % 10 mm example
%   [V,fig] = visualize_SAFT_peak50(15);    % choose a different depth in mm
%   visualize_SAFT_peak50(10,true)          % also export the figure here
%
% Keep this file and SAFT_param_peak50.mat together. The MAT file includes
% both the original 251 x 69 measurements and the smoothed folded profiles.
% For beamforming, use only the SAFT_param variable, without any rescaling:
%   S = load('SAFT_param_peak50.mat','SAFT_param');
%   [PA,SAFT,SAFT_CF] = PA_SAFT(double(RF),S.SAFT_param);
% RF must be signed, centered A-lines x samples. Match the acquisition grid.
%
% V.delay_samples and V.delay_ns have one row per retained depth and one
% column per signed offset (-34:34). NaN marks unused neighbors. Positive
% shifts read later RF samples. V.applied_samples contains the exact integer
% shifts after PA_SAFT's round(sample + shift).
arguments
    depth_mm (1,1) double {mustBeFinite} = 10
    savePNG (1,1) logical = false
end
here=fileparts(mfilename('fullpath'));
data=load(fullfile(here,'SAFT_param_peak50.mat'),'SAFT_param','peak50');
p=data.SAFT_param;
d=data.peak50;

% PA_SAFT computes Nez but then zeros Nez:end on these 2500-sample traces.
sample=(p.Nsz+1:p.Nez-1)';
row=sample-p.Nsz;
z=d.tableDepth_mm(row);
assert(max(abs(z-sample*p.dr))<1e-8 && isequal(d.offsets,-34:34), ...
    'Depth or aperture grid differs from the wire calibration.');
assert(depth_mm>=z(1) && depth_mm<=z(end), ...
    'Choose a retained depth from %.6g to %.6g mm.',z(1),z(end));
[~,j]=min(abs(z-depth_mm));
N=p.N_saft(row); K=N-1; offset=d.offsets;
use=abs(offset)<=K;
lookup=[zeros(numel(row),1) p.time_delay(row,1:max(abs(offset)))];
shifts=lookup(:,1+abs(offset));
shifts(~use)=NaN;
delay_ns=shifts*(1e9/d.fs_Hz);

% Reconstruct the symmetric, floor-corrected amplitude used by Peak50.
% Row maxima were normalized after folding and smoothing along depth.
% The aperture extends to the OUTERMOST 50% crossing, subject to timing
% support and a minimum of one neighbor per side. Outside the fitted range
% the saved table retains its geometric fallback.
fold=d.foldedAmplitude(row,1+abs(offset));
V=struct('depth_mm',z,'sample',sample,'offset',offset,'N_saft',N, ...
    'neighborsPerSide',K,'totalLines',2*K+1,'active',use, ...
    'delay_samples',shifts,'delay_ns',delay_ns, ...
    'applied_samples',round(sample+shifts)-sample,'calibrated',d.calibrated(row), ...
    'foldedAmplitude',fold,'maxPositiveRF',d.maxPositiveRF, ...
    'frame',d.frame,'wireDepth_mm',d.wireDepth_mm,'centerClipped',d.centralClip, ...
    'selectedRow',j,'threshold',d.threshold,'SAFT_param',p);
fprintf('%.4f mm, sample %d, N_saft = %d, %d neighbors per side, %d lines total.\n', ...
    z(j),sample(j),N(j),K(j),V.totalLines(j));
if ~V.calibrated(j)
    fprintf('Geometric fallback at this depth. The wire calibration has no profile here.\n');
end

% Preserve physical depth spacing. Only the display combines repeat depths.
[wireZ,~,group]=unique(d.wireDepth_mm);
raw=nan(numel(wireZ),numel(offset));
for n=1:numel(wireZ)
    raw(n,:)=median(d.maxPositiveRF(group==n,:),1);
end
[~,nearest]=min(abs(wireZ-z(j)));
ink=[.09 .17 .26]; blue=[.04 .32 .64]; green=[.01 .46 .35];
orange=[.82 .30 .06]; gray=[.48 .52 .58];
fig=figure('Color','w','Name','Peak50 wire calibration','NumberTitle','off', ...
    'Position',[35 40 1460 875]);
tl=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
title(tl,'Peak50 calibration for circular PA SAFT','FontSize',18,'Color',ink);
subtitle(tl,sprintf('%.0f MHz sampling, %d A-lines per turn, %.1f mm rotation radius, %.0f mm focus', ...
    d.fs_Hz/1e6,d.linesPerTurn,d.rotationRadius_mm,d.focalDepth_mm),'FontSize',12);

ax=nexttile(tl); hold(ax,'on');
stairs(ax,z,d.geometricN(row),'--','Color',gray,'LineWidth',1.6);
stairs(ax,z,N,'Color',green,'LineWidth',2.3);
plot(ax,z(j),N(j),'o','MarkerFaceColor',green,'MarkerEdgeColor','w','MarkerSize',8);
depthAxes(ax,z,d.focalDepth_mm);
ylabel(ax,'N_{saft} (center plus one side)'); grid(ax,'on'); ylim(ax,[0 max(N)+2]);
title(ax,'Aperture by depth');
legend(ax,{'Geometric with minimum pair','Peak50',sprintf('%.2f mm, %d lines total',z(j),V.totalLines(j))}, ...
    'Location','northeast','Box','off','FontSize',10);

ax=nexttile(tl);
h=imagesc(ax,z,offset,delay_ns.'); h.AlphaData=isfinite(delay_ns.');
set(ax,'YDir','normal','Color',[.93 .94 .96]); hold(ax,'on');
diverging=interp1([0 .5 1],[.05 .28 .62;1 1 1;.73 .13 .06],linspace(0,1,257));
colormap(ax,diverging);
bound=ceil(max(abs(delay_ns(use)))/10)*10;
clim(ax,[-bound bound]); c=colorbar(ax); c.Label.String='Signed delay (ns)';
depthAxes(ax,z,d.focalDepth_mm);
ylim(ax,[-1 1]*(max(K)+1)); ylabel(ax,'A-line offset');
title(ax,'Signed RF shifts inside the Peak50 aperture');

ax=nexttile(tl);
% Flat cells use midpoints of distinct physical depths as bin edges.
edges=[wireZ(1)-diff(wireZ(1:2))/2; (wireZ(1:end-1)+wireZ(2:end))/2; ...
    wireZ(end)+diff(wireZ(end-1:end))/2];
yb=[offset-.5 offset(end)+.5];
pcolor(ax,edges,yb,raw([1:end end],[1:end end]).');
shading(ax,'flat'); hold(ax,'on'); colormap(ax,parula(256)); clim(ax,[0 1]);
c=colorbar(ax); c.Label.String='Fraction of ADC full scale';
inside=z>=edges(1) & z<=edges(end);
plot(ax,z(inside),[K(inside)+.5 -K(inside)-.5],'w-','LineWidth',1.3);
depthAxes(ax,z,d.focalDepth_mm); ylim(ax,yb([1 end])); ylabel(ax,'A-line offset');
title(ax,'Measured positive RF peaks across 69 A-lines');
subtitle(ax,'White lines mark aperture edges. Repeated depths show the median.');

ax=nexttile(tl); hold(ax,'on'); grid(ax,'on');
if V.calibrated(j)
    a=fold(j,:);
    plot(ax,offset,a,'-o','Color',blue,'LineWidth',1.6,'MarkerSize',3.7, ...
        'MarkerFaceColor',blue,'DisplayName','Smoothed symmetric RF profile');
    yline(ax,d.threshold,'--','Color',orange,'LineWidth',1.6,'DisplayName','50% threshold');
    xlabelText='Normalized peak amplitude';
    subtitleText=sprintf('N_{saft} = %d. The aperture includes the center and %d neighbors on each side.',N(j),K(j));
else
    a=raw(nearest,:);
    plot(ax,offset,a,'-o','Color',blue,'LineWidth',1.6,'MarkerSize',3.7, ...
        'DisplayName',sprintf('Nearest wire data at %.2f mm',wireZ(nearest)));
    xlabelText='Fraction of ADC full scale';
    subtitleText='Geometric fallback. The profile shows the nearest measured depth.';
end
xline(ax,[-K(j) K(j)],':','Color',green,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[-K(j) K(j)],a(abs(offset)==K(j)),'o','MarkerFaceColor',green, ...
    'MarkerEdgeColor','w','MarkerSize',8,'DisplayName','Outermost included pair');
xlim(ax,offset([1 end])); ylim(ax,[0 1.08]); xlabel(ax,'A-line offset'); ylabel(ax,xlabelText);
title(ax,sprintf('Aperture selection at %.2f mm',z(j))); subtitle(ax,subtitleText);
legend(ax,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',9);
set(findall(fig,'Type','axes'),'FontName','Arial','FontSize',11,'Box','on','Layer','top','TickDir','out');
if savePNG
    exportgraphics(fig,fullfile(here,'visualize_SAFT_peak50.png'),'Resolution',150);
end
end

function depthAxes(ax,z,f)
xlim(ax,z([1 end]));
xline(ax,f,':','Color',[.25 .25 .25],'LineWidth',1.2,'HandleVisibility','off');
xlabel(ax,'Depth from probe surface (mm)');
end
