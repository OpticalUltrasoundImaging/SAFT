function [results, runDir] = run_wirephantom_SAFT_linear(options)
% Run from Taylor_SAFT. Each call writes a separate wire_phantom_linear run.
% [results, folder] = run_wirephantom_SAFT_linear;
% Quick trial: run_wirephantom_SAFT_linear(DelayMultiplier=1.2, ...
%     MaxNeighborsPerSide=12, Frames=[50 160 300], SaveEnvelopes=false)
% "SAFT" in the comparison plots denotes SAFT with coherence weighting.
% The MAT and CSV outputs distinguish Original, SAFT and SAFT_CF.
% SNR_dB and Contrast_dB keep the axial threshold method. SNR2D_dB and
% Contrast2D_dB use two fixed side regions at the Original peak depth.
% BackgroundOffsets=[60 90] means +/-60 through +/-90 A-lines, inclusive.
% BackgroundHalfDepth=36 means +/-36 samples (+/-0.30 mm).
arguments
    options.DelayMultiplier (1,1) double {mustBeFinite,mustBeNonnegative} = 1.5
    options.MaxNeighborsPerSide (1,1) double {mustBeInteger,mustBeNonnegative} = 250
    options.Frames (1,:) double {mustBeInteger,mustBePositive} = 50:10:300
    options.SaveEnvelopes (1,1) logical = true
    options.BackgroundOffsets (1,2) double {mustBeInteger,mustBePositive} = [60 90]
    options.BackgroundHalfDepth (1,1) double {mustBeInteger,mustBePositive} = 36
    options.DataFolder (1,1) string = "C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai"
end
here = fileparts(mfilename('fullpath'));
cfg = options;
% For comparisons across runs, a cap of 250 leaves the saved aperture intact.
% MaxNeighborsPerSide=5 limits each depth to at most 11 contributing lines.
cfg.fileID = '112221';
cfg.inputFile = fullfile(cfg.DataFolder,[cfg.fileID 'PAUS.bin']);
cfg.reader = which('ReadFilePAUS');
cfg.beamformer = which('PA_SAFT');
cfg.snrHelper = which('PA_snr_contrast');
assert(~isempty(cfg.reader),'Add the folder containing ReadFilePAUS.m to the MATLAB path.');
assert(strcmpi(cfg.beamformer,fullfile(here,'PA_SAFT.m')) && ...
    strcmpi(cfg.snrHelper,fullfile(here,'PA_snr_contrast.m')), ...
    'Run from Taylor_SAFT so the correct local helpers are used.');
cfg.radius_mm = 6.2;
cfg.soundSpeed_m_s = 1500;
cfg.fs_Hz = 180e6;
cfg.lines = 1000;
cfg.depthSamples = 2500;
cfg.dz_mm = 1000*cfg.soundSpeed_m_s/cfg.fs_Hz;
cfg.dTheta = 2*pi/cfg.lines;
cfg.diameter_mm = 8.5;
cfg.centerFrequency_Hz = 25e6;
cfg.focalDepth_mm = 15;
cfg.filterOrder = 260;
cfg.passband_Hz = [9 22.5]*1e6;
cfg.roiHalfWidth = 50;
cfg.roiHalfDepth = 50;
assert(cfg.BackgroundOffsets(1)>cfg.roiHalfWidth && ...
    cfg.BackgroundOffsets(1)<cfg.BackgroundOffsets(2) && cfg.BackgroundOffsets(2)<cfg.lines/2, ...
    'BackgroundOffsets must increase, start beyond the wire ROI and end below half a turn.');
cfg.drop_dB = 20;
cfg.backgroundStart = 765;
cfg.displayRange_dB = 45;
cfg.plottedMethod = 'SAFT_CF';
cfg.methodNames = ["Original","SAFT","SAFT_CF"];
cfg.matlabVersion = version;
assert(~isempty(cfg.Frames) && numel(unique(cfg.Frames))==numel(cfg.Frames), ...
    'Provide a nonempty list of unique frame numbers.');
inputInfo = dir(cfg.inputFile);
bytesPerFrame = 2*8192*cfg.lines;
assert(isscalar(inputInfo) && mod(inputInfo.bytes,bytesPerFrame)==0 && ...
    max(cfg.Frames)<=inputInfo.bytes/bytesPerFrame,'Check the binary file and frame range.');
cfg.inputBytes = inputInfo.bytes;
cfg.inputModified = inputInfo.date;

% Never scale an already scaled delay table when running another parameter set.
source = load(fullfile(here,'SAFT_param.mat'),'SAFT_param');
p = source.SAFT_param;
assert(abs(p.dr-cfg.dz_mm)<1e-10 && p.Nez<cfg.depthSamples,'Check SAFT depth calibration.');
p.time_delay = p.time_delay*cfg.DelayMultiplier;
p.N_saft = min(p.N_saft,1+cfg.MaxNeighborsPerSide);
% PA_SAFT evaluates Nez, then zeros Nez:end. Check all active lookups first.
iz = (p.Nsz+1:p.Nez)';
active = (1:size(p.time_delay,2)) < p.N_saft(:);
sampleIndex = round(iz+p.time_delay);
assert(all(sampleIndex(active)>=1 & sampleIndex(active)<=cfg.depthSamples), ...
    'An active delay goes outside the RF data. Check DelayMultiplier.');
cfg.validDepth = (p.Nsz+1):(p.Nez-1);
assert(2*cfg.BackgroundHalfDepth+1<=numel(cfg.validDepth),'Background is too tall.');
edges = cfg.passband_Hz/(cfg.fs_Hz/2);
kernel = fir2(cfg.filterOrder,[0 edges(1) edges(1) edges(2) edges(2) 1],[0 0 1 1 0 0]);

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
runDir = fullfile(here,'wire_phantom_linear',sprintf('%s_delay%g_cap%d', ...
    stamp,cfg.DelayMultiplier,max(p.N_saft)-1));
[ok,msg,id] = mkdir(runDir);
assert(ok && isempty(id),'Cannot create a new run folder: %s',msg);
if cfg.SaveEnvelopes
    mkdir(fullfile(runDir,'envelopes'));
end
fprintf('Output folder: %s\n',runDir);
copyfile([mfilename('fullpath') '.m'],fullfile(runDir,'run_wirephantom_SAFT_linear.m.txt'));
save(fullfile(runDir,'settings.mat'),'cfg','p','kernel');
nFrames = numel(cfg.Frames);
metrics = cell(nFrames,3);
profiles = cell(nFrames,3);
centroidInfo = struct('raw',zeros(nFrames,2),'saft',zeros(nFrames,2), ...
    'saftcf',zeros(nFrames,2),'frameNumbers',cfg.Frames);
peakFields = {'raw','saft','saftcf'};
for k = 1:nFrames
    frame = cfg.Frames(k);
    fprintf('Frame %d (%d/%d) ... ',frame,k,nFrames);
    t = tic;
    acquisition = ReadFilePAUS(char(cfg.DataFolder),frame,cfg.fileID);
    rf = acquisition{1}(1:cfg.depthSamples,:).';
    clear acquisition
    rf(:,1:200) = 0;
    % Keep the existing RF compensation and scale of each PA_SAFT branch.
    % Skip PA_reconstruction and all post-log normalization for measurements.
    [original,saft,saftCF] = PA_SAFT(rf,p);
    envelopes = {linearEnvelope(original,kernel),linearEnvelope(saft,kernel), ...
        linearEnvelope(saftCF,kernel)};
    clear original saft saftCF rf
    [rawLine,rawSample] = findPeak(envelopes{1},cfg.validDepth);
    offsets = (-cfg.roiHalfWidth:cfg.roiHalfWidth)';
    rows = mod(rawLine-1+offsets,cfg.lines)+1; % circular angular axis
    cols = intersect(rawSample+(-cfg.roiHalfDepth:cfg.roiHalfDepth),cfg.validDepth);
    % Define the same two background regions for every reconstruction.
    side = sideRegions(rawLine,rawSample,cfg);
    for m = 1:3
        [metrics{k,m},profiles{k,m}] = measureWire(envelopes{m},rows,cols, ...
            offsets,frame,cfg.methodNames(m),cfg,side);
        centroidInfo.(peakFields{m})(k,:) = [metrics{k,m}.PeakLine metrics{k,m}.PeakSample];
    end
    % Retain the Original polar view for checking the two boxes after the run.
    viewOffsets = -(cfg.BackgroundOffsets(2)+8):(cfg.BackgroundOffsets(2)+8);
    viewLines = mod(rawLine-1+viewOffsets,cfg.lines)+1;
    halfView = max(120,cfg.BackgroundHalfDepth+8);
    viewDepths = intersect(rawSample+(-halfView:halfView),cfg.validDepth);
    profiles{k,1}.regionView = struct('offsets',viewOffsets,'samples',viewDepths, ...
        'envelope',single(envelopes{1}(viewLines,viewDepths)));
    % Regrid a wire-centered Cartesian detail on the same scale for all methods.
    % Local axes are tangential and radial at the raw wire peak.
    detailAxis = linspace(-2.5,2.5,251);
    [u,v] = meshgrid(detailAxis);
    rCenter = cfg.radius_mm+rawSample*cfg.dz_mm;
    angleQuery = mod(rawLine-1+atan2(u,rCenter+v)/cfg.dTheta,cfg.lines)+1;
    depthQuery = (hypot(u,rCenter+v)-cfg.radius_mm)/cfg.dz_mm;
    for m = 1:3
        padded = [envelopes{m}; envelopes{m}(1,:)];
        profiles{k,m}.detail = single(interp2(padded,depthQuery,angleQuery,'linear',0));
        profiles{k,m}.detailAxis_mm = detailAxis;
    end
    if cfg.SaveEnvelopes
        % Single precision on disk only. Metrics use the double arrays above.
        envRaw = single(envelopes{1});
        envSAFT = single(envelopes{2});
        envSAFTCF = single(envelopes{3});
        save(fullfile(runDir,'envelopes',sprintf('linear_%s_%03d.mat',cfg.fileID,frame)), ...
            'frame','envRaw','envSAFT','envSAFTCF','-v6');
    end
    fprintf('depth %.3f mm, FWHM %.3f -> %.3f mm (%.1f s)\n', ...
        metrics{k,1}.Depth_mm,metrics{k,1}.FWHM_mm,metrics{k,3}.FWHM_mm,toc(t));
end

% Each row of the wide table represents one acquisition, including the focus.
measurements = struct2table(vertcat(metrics{:}));
n = nFrames;
depths = reshape(measurements.Depth_mm,n,3);
depth = mean(depths,2);
lambda = cfg.soundSpeed_m_s*1000/cfg.centerFrequency_Hz;
NA = (cfg.diameter_mm/2)./hypot(cfg.diameter_mm/2,depth);
theory = lambda./(0.9*NA);
comparison = table(cfg.Frames(:),depth,theory,'VariableNames', ...
    {'Frame','MeanDepth_mm','TheoryFWHM_mm'});
for m = 1:3
    ii = (m-1)*n+(1:n);
    prefix = cfg.methodNames(m) + "_";
    comparison.(prefix+"FWHM_mm") = measurements.FWHM_mm(ii);
    comparison.(prefix+"SNR_dB") = measurements.SNR_dB(ii);
    comparison.(prefix+"Contrast_dB") = measurements.Contrast_dB(ii);
    comparison.(prefix+"SNR2D_dB") = measurements.SNR2D_dB(ii);
    comparison.(prefix+"Contrast2D_dB") = measurements.Contrast2D_dB(ii);
end
comparison.WidthReduction_pct = 100*(1-comparison.SAFT_CF_FWHM_mm./comparison.Original_FWHM_mm);
comparison.SNRgain_dB = comparison.SAFT_CF_SNR_dB-comparison.Original_SNR_dB;
comparison.ContrastGain_dB = comparison.SAFT_CF_Contrast_dB-comparison.Original_Contrast_dB;
comparison.SNRgain2D_dB = comparison.SAFT_CF_SNR2D_dB-comparison.Original_SNR2D_dB;
comparison.ContrastGain2D_dB = comparison.SAFT_CF_Contrast2D_dB-comparison.Original_Contrast2D_dB;
comparison.SAFT_CF_Depth_mm = depths(:,3);
comparison.SAFT_CF_FWHM_lines = measurements.FWHM_lines(2*n+(1:n));
comparison.SAFT_CF_BelowTwoIntervals = comparison.SAFT_CF_FWHM_lines<2;
measurements = sortrows(measurements,{'Frame','Method'});
% Compact run summary for comparing delays and aperture settings.
summary = table(cfg.methodNames(:),'VariableNames',{'Method'});
summary.DelayMultiplier = repmat(cfg.DelayMultiplier,3,1);
summary.MaxUsedNeighborsPerSide = repmat(max(p.N_saft)-1,3,1);
for m = 1:3
    subset = measurements(measurements.Method==cfg.methodNames(m),:);
    summary.Frames(m) = height(subset);
    summary.MedianFWHM_mm(m) = median(subset.FWHM_mm);
    summary.MedianSNR_dB(m) = median(subset.SNR_dB);
    summary.MedianContrast_dB(m) = median(subset.Contrast_dB);
    summary.MedianSNR2D_dB(m) = median(subset.SNR2D_dB);
    summary.MedianContrast2D_dB(m) = median(subset.Contrast2D_dB);
    summary.MedianSNRChange_dB(m) = median(subset.SNR2D_dB-subset.SNR_dB);
    summary.MedianContrastChange_dB(m) = median(subset.Contrast2D_dB-subset.Contrast_dB);
    summary.MinFitR2(m) = min(subset.FitR2);
    summary.OutsideROICount(m) = nnz(subset.GlobalOutsideROI);
end
disp(summary);
writetable(summary,fullfile(runDir,'summary.csv'));
results = struct('settings',cfg,'summary',summary,'comparison',comparison,'measurements',measurements, ...
    'centroidInfo',centroidInfo,'profiles',{profiles});
save(fullfile(runDir,'results.mat'),'results','-v7');
save(fullfile(runDir,'centroidInfo.mat'),'centroidInfo');
writetable(comparison,fullfile(runDir,'comparison.csv'));
writetable(measurements,fullfile(runDir,'measurements.csv'));
plotBackgroundComparison(comparison,cfg,runDir);
plotBackgroundRegions(profiles,comparison,cfg,runDir);
plotPerformance(comparison,cfg,runDir);
plotProfiles(profiles,comparison,cfg,runDir);
plotReconstructions(profiles,comparison,cfg,runDir);
fprintf('Finished %d frames. Saved results in %s\n',nFrames,runDir);
end

function env = linearEnvelope(rf,kernel)
% Row-wise FIR convolution and Hilbert transform along depth.
filtered = conv2(rf,kernel(:).','same');
env = abs(hilbert(filtered.')).';
assert(all(isfinite(env(:))) && any(env(:)>0),'Nonfinite or empty linear envelope.');
end

function [line,sample] = findPeak(env,depths)
search = env(:,depths);
[~,index] = max(search(:));
[line,col] = ind2sub([size(env,1),numel(depths)],index);
sample = depths(col);
end

function side = sideRegions(rawLine,rawSample,cfg)
% Use fixed offsets from the unprocessed wire location, independent of SAFT.
d = cfg.BackgroundOffsets(1):cfg.BackgroundOffsets(2);
side.left = mod(rawLine-1-fliplr(d),cfg.lines)+1;
side.right = mod(rawLine-1+d,cfg.lines)+1;
side.samples = intersect(rawSample+(-cfg.BackgroundHalfDepth:cfg.BackgroundHalfDepth),cfg.validDepth);
side.clipped = numel(side.samples)<2*cfg.BackgroundHalfDepth+1;
side.referenceLine = rawLine;
side.referenceSample = rawSample;
end

function [r,q] = measureWire(env,rows,cols,offsets,frame,method,cfg,side)
roi = env(rows,cols);
[profile,depthAtLine] = max(roi,[],2);
[peak,peakRow] = max(profile);
line = rows(peakRow);
sample = cols(depthAtLine(peakRow));
[globalLine,globalSample] = findPeak(env,cfg.validDepth);
% Use the demo's one-based time convention, z = iz*c/fs.
depth = sample*cfg.dz_mm;
radius = cfg.radius_mm+depth;
pitch = radius*cfg.dTheta;
% Fit the original gauss1 model in A-line units using the linear projection.
% MATLAB gauss1 uses a*exp(-((x-b)/c)^2).
assert(peak>0,'Frame %d has no signal in the shared ROI.',frame);
[model,gof,fitOutput] = fit(offsets,profile/peak,'gauss1');
widthLines = 2*sqrt(log(2))*abs(model.c1);
fitCurve = peak*model(offsets);
% Use only measured depths, excluding the zero-padded part of the A-line.
window = cfg.validDepth;
trace = env(line,window).';
start = max(1,cfg.backgroundStart-window(1)+1);
[snrDB,contrastDB,snrLinear,contrastLinear,bg] = PA_snr_contrast( ...
    trace,sample-window(1)+1,cfg.drop_dB,start);
% Keep the peak identical. Pool linear pixels before computing sample std
% and mean, matching PA_snr_contrast's amplitude and dB conventions.
side.values = env([side.left side.right],side.samples);
pixels = side.values(:);
bgMean = mean(pixels);
bgStd = std(pixels,0);
r.Frame = frame;
r.Method = method;
r.PeakLine = line;
r.PeakSample = sample;
r.Depth_mm = depth;
r.Radius_mm = radius;
r.Pitch_mm = pitch;
r.GlobalLine = globalLine;
r.GlobalSample = globalSample;
r.GlobalOutsideROI = ~ismember(globalLine,rows) || ~ismember(globalSample,cols);
r.PeakAtROIEdge = ismember(line,rows([1 end])) || ismember(sample,cols([1 end]));
r.PeakEnvelope = peak;
r.FWHM_lines = widthLines;
r.FWHM_mm = widthLines*pitch;
r.BelowTwoIntervals = widthLines<2;
r.FitR2 = gof.rsquare;
r.FitConverged = fitOutput.exitflag>0;
r.FitCenterOffset_lines = model.b1;
r.SNR_dB = snrDB;
r.Contrast_dB = contrastDB;
r.SNR_linear = snrLinear;
r.Contrast_linear = contrastLinear;
r.BackgroundMean = bg.bg_mean;
r.BackgroundStd = bg.bg_std;
r.BackgroundCount = bg.PA_bg_len;
r.LeftCrossing = bg.left_idx_below+window(1)-1;
r.RightCrossing = bg.right_idx_below+window(1)-1;
r.BothCrossingsFound = trace(bg.left_idx_below)<bg.thr && trace(bg.right_idx_below)<bg.thr;
r.Background2DMean = bgMean;
r.Background2DStd = bgStd;
r.Background2DCount = numel(pixels);
r.Background2DClipped = side.clipped;
r.Background2DRefLine = side.referenceLine;
r.Background2DRefSample = side.referenceSample;
r.Background2DStartSample = side.samples(1);
r.Background2DEndSample = side.samples(end);
r.SNR2D_linear = peak/max(bgStd,eps);
r.Contrast2D_linear = peak/max(bgMean,eps);
r.SNR2D_dB = 20*log10(r.SNR2D_linear);
r.Contrast2D_dB = 20*log10(r.Contrast2D_linear);
r.SNRChange_dB = r.SNR2D_dB-snrDB;
r.ContrastChange_dB = r.Contrast2D_dB-contrastDB;
q = struct('roi',roi,'lines',rows,'samples',cols,'offsets',offsets, ...
    'lateral_mm',offsets*pitch,'profile',profile,'fitCurve',fitCurve, ...
    'fitCoefficients',coeffvalues(model),'trace',trace,'background',bg,'background2D',side);
end

function plotBackgroundComparison(T,cfg,runDir)
% One panel per reconstruction and metric. Match scales across each row.
[depth,order] = sort(T.MeanDepth_mm);
T = T(order,:);
fig = figure('Color','w','Position',[40 60 1370 740],'Name','Background comparison');
layout = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
title(layout,'Wire phantom    |    Effect of background selection');
names = ["Original","SAFT (plain)","SAFT"];
metrics = ["SNR","Contrast"];
for j = 1:2
    fields = cfg.methodNames+"_"+metrics(j);
    a = T{:,cellstr(fields+"_dB")};
    b = T{:,cellstr(fields+"2D_dB")};
    limits = [floor(min([a(:);b(:)]))-1 ceil(max([a(:);b(:)]))+1];
    for m = 1:3
        ax = nexttile(layout);
        hold(ax,'on');
        plot(ax,depth,a(:,m),'-o','Color',[0.09 0.31 0.63],'LineWidth',1.6, ...
            'MarkerSize',4,'DisplayName','Axial background (20 dB threshold)');
        plot(ax,depth,b(:,m),'-s','Color',[0.80 0.29 0.06],'LineWidth',1.6, ...
            'MarkerSize',4,'DisplayName','Fixed 2D background (two side regions)');
        if min(depth)<cfg.focalDepth_mm && max(depth)>cfg.focalDepth_mm
            xline(ax,cfg.focalDepth_mm,':','Color',[0.4 0.4 0.4],'HandleVisibility','off');
        end
        xlim(ax,[floor(min(depth))-0.2 ceil(max(depth))+0.2]);
        ylim(ax,limits);
        grid(ax,'on'); ax.GridAlpha = 0.13; ax.FontSize = 11;
        if j==1, title(ax,names(m)); end
        if m==1, ylabel(ax,metrics(j)+" (dB)"); end
        if j==1 && m==1
            lg = legend(ax,'Orientation','horizontal','Box','off');
            lg.Layout.Tile = 'north';
        end
    end
end
xlabel(layout,'Mean wire depth from probe surface (mm)    |    Dotted line at 15 mm focus','FontSize',12);
exportgraphics(fig,fullfile(runDir,'background_comparison.png'),'Resolution',160);
end

function plotBackgroundRegions(profiles,T,cfg,runDir)
% Show the actual background pixels in polar coordinates on the Original.
[~,near] = min(T.MeanDepth_mm);
[~,focus] = min(abs(T.MeanDepth_mm-cfg.focalDepth_mm));
[~,far] = max(T.MeanDepth_mm);
examples = unique([near focus far],'stable');
fig = figure('Color','w','Position',[40 40 1240 830],'Name','Background regions');
layout = tiledlayout(fig,numel(examples),2,'TileSpacing','compact','Padding','compact');
title(layout,'Original envelope    |    Blue segments and cyan boxes mark background samples');
for k = examples
    q = profiles{k,1};
    s = q.background2D;
    z = cfg.validDepth*cfg.dz_mm;
    l = q.background.left_idx_below;
    h = q.background.right_idx_below;
    peak = q.background.peak;
    ax = nexttile(layout);
    hold(ax,'on');
    y = 20*log10(max(q.trace/peak,eps));
    plot(ax,z,y,'Color',[0.87 0.32 0.06],'LineWidth',1.1);
    for idx = {1:l,h:numel(z)}
        plot(ax,z(idx{1}),y(idx{1}),'Color',[0.09 0.31 0.63],'LineWidth',0.85);
    end
    yline(ax,-cfg.drop_dB,':','Color',[0.4 0.4 0.4]);
    plot(ax,s.referenceSample*cfg.dz_mm,0,'o','MarkerFaceColor',[0.87 0.32 0.06], ...
        'MarkerEdgeColor','w','MarkerSize',6);
    xlim(ax,z([1 end])); ylim(ax,[-80 5]); grid(ax,'on'); ax.GridAlpha = 0.12;
    ylabel(ax,'Relative amplitude (dB)');
    title(ax,sprintf('Frame %d    |    Peak A-line %d',T.Frame(k),s.referenceLine));
    if k==examples(end), xlabel(ax,'Depth (mm)'); end
    v = q.regionView;
    ax = nexttile(layout);
    imagesc(ax,v.offsets,v.samples*cfg.dz_mm, ...
        20*log10(max(double(v.envelope.')/peak,eps)),[-60 0]);
    colormap(ax,gray(256));
    hold(ax,'on');
    for x = [-cfg.BackgroundOffsets(2) cfg.BackgroundOffsets(1)]
        rect = [x-0.5 (s.samples(1)-0.5)*cfg.dz_mm numel(s.left) numel(s.samples)*cfg.dz_mm];
        rectangle(ax,'Position',rect,'EdgeColor',[0.05 0.97 0.91],'LineWidth',1.7);
    end
    plot(ax,0,s.referenceSample*cfg.dz_mm,'+','Color',[1 0.42 0.04],'MarkerSize',10,'LineWidth',1.8);
    title(ax,sprintf('Frame %d    |    Wire at %.2f mm',T.Frame(k),s.referenceSample*cfg.dz_mm));
    ylabel(ax,'Depth (mm)');
    if k==examples(end), xlabel(ax,'A-line offset from Original peak'); end
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'dB relative to Original peak';
exportgraphics(fig,fullfile(runDir,'background_regions.png'),'Resolution',150);
end

function plotPerformance(T,cfg,runDir)
% x coordinate is the three-method mean depth, as in the original analysis.
[depth,order] = sort(T.MeanDepth_mm);
T = T(order,:);
fig = figure('Color','w','Position',[50 40 1160 930],'Name','Wire phantom performance');
layout = tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
title(layout,sprintf('Wire phantom  |  Axial background  |  %d frames  |  delay multiplier %g',height(T),cfg.DelayMultiplier));
ylabelText = {'Lateral FWHM (mm)','SNR (dB)','Contrast (dB)'};
fields = ["FWHM_mm","SNR_dB","Contrast_dB"];
for j = 1:3
    ax = nexttile(layout);
    hold(ax,'on');
    plot(ax,depth,T.("Original_"+fields(j)),'-o','LineWidth',1.65, ...
        'Color',[0.10 0.32 0.65],'MarkerSize',5,'DisplayName','Original');
    plot(ax,depth,T.("SAFT_CF_"+fields(j)),'-s','LineWidth',1.65, ...
        'Color',[0.82 0.28 0.08],'MarkerSize',5,'DisplayName','SAFT');
    if j==1
        plot(ax,depth,T.TheoryFWHM_mm,'--','LineWidth',1.5, ...
            'Color',[0.16 0.47 0.35],'DisplayName','Theory');
    end
    xline(ax,cfg.focalDepth_mm,':','Focus','Color',[0.35 0.35 0.35], ...
        'HandleVisibility','off','LabelOrientation','horizontal');
    xlim(ax,[floor(min(depth))-0.1 ceil(max(depth))+0.1]);
    ylabel(ax,ylabelText{j});
    ax.FontSize = 12;
    grid(ax,'on');
    ax.GridAlpha = 0.13;
    if j==1
        lg = legend(ax,'Orientation','horizontal','Box','off');
        lg.Layout.Tile = 'north';
    end
end
xlabel(layout,'Acoustic depth from probe surface (mm)','FontSize',13);
exportgraphics(fig,fullfile(runDir,'performance.png'),'Resolution',170);
end

function plotProfiles(profiles,T,cfg,runDir)
% Display the measured lateral projections and actual fitted curves.
nCols = min(5,height(T));
nRows = ceil(height(T)/nCols);
fig = figure('Color','w','Position',[30 30 1500 max(420,190*nRows)],'Name','Lateral profiles');
layout = tiledlayout(fig,nRows,nCols,'TileSpacing','compact','Padding','compact');
title(layout,'Wire profiles and Gaussian fits  |  Original (blue) and SAFT (orange)');
colors = [0.10 0.32 0.65; 0.82 0.28 0.08];
for k = 1:height(T)
    ax = nexttile(layout);
    hold(ax,'on');
    for m = [1 3]
        q = profiles{k,m};
        color = colors(1+(m==3),:);
        scale = max(q.profile);
        plot(ax,q.lateral_mm,q.profile/scale,'.','Color',color,'MarkerSize',6);
        plot(ax,q.lateral_mm,q.fitCurve/scale,'Color',color,'LineWidth',1.2);
    end
    title(ax,sprintf('#%d   %.2f mm',cfg.Frames(k),T.MeanDepth_mm(k)));
    xlim(ax,[-4 4]); ylim(ax,[0 1.18]); grid(ax,'on');
    ax.GridAlpha = 0.1;
end
xlabel(layout,'Lateral distance from original peak A-line (mm)');
ylabel(layout,'Linear envelope relative to profile maximum');
exportgraphics(fig,fullfile(runDir,'lateral_profiles.png'),'Resolution',150);
end

function plotReconstructions(profiles,T,cfg,runDir)
% Show the shallowest, nearest-focus and deepest examples, using a common ROI.
[~,near] = min(T.MeanDepth_mm);
[~,focus] = min(abs(T.MeanDepth_mm-cfg.focalDepth_mm));
[~,far] = max(T.MeanDepth_mm);
examples = unique([near focus far],'stable');
fig = figure('Color','w','Position',[20 20 1080 980],'Name','Wire image comparison');
layout = tiledlayout(fig,numel(examples),3,'TileSpacing','compact','Padding','compact');
title(layout,sprintf('Wire-centered Cartesian views  |  %g dB display',cfg.displayRange_dB));
labels = ["Original","SAFT (plain)","SAFT"];
for k = examples
    for m = 1:3
        q = profiles{k,m};
        img = double(q.detail);
        db = 20*log10(max(img/max(img(:)),eps));
        ax = nexttile(layout);
        imagesc(ax,q.detailAxis_mm,q.detailAxis_mm,db,[-cfg.displayRange_dB 0]);
        axis(ax,'image','xy');
        title(ax,sprintf('%s  |  #%d, %.2f mm',labels(m),T.Frame(k),T.MeanDepth_mm(k)));
    end
end
colormap(fig,hot(256));
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'dB relative to each image peak';
xlabel(layout,'Tangential offset (mm)');
ylabel(layout,'Radial offset (mm)');
exportgraphics(fig,fullfile(runDir,'wire_images.png'),'Resolution',160);
end
