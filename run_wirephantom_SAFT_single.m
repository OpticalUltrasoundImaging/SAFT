function [results, runDir] = run_wirephantom_SAFT_single(frame,options)
% Single-frame wire phantom analysis with fixed 2D background regions only.
% Run from Taylor_SAFT with ReadFilePAUS on the MATLAB path.
% [results,runDir] = run_wirephantom_SAFT_single(250);
% run_wirephantom_SAFT_single(160,DelayMultiplier=1.2,MaxNeighborsPerSide=12)
% RF plot defaults to the SAFT-CF envelope peak in the shared wire ROI. Override with RFCenterLine and
% RFCenterSample (one-based indices). RFHalfWindow is in RF samples.
% results.positivePeaks69 contains positive maxima for offsets -34:34
% in that same RF window. Row 35 is the center. A missing positive lobe
% is NaN. results.rfView.rf69 stores the undelayed traces in row order.
% Empirical ("ideal") RF delays use signed minima at or before 15 mm, maxima
% beyond 15 mm. The first occurrence wins ties, as in MATLAB min/max.
% Methods 1-3 are Original, SAFT, SAFT_CF. Methods 4-5 are the corresponding
% SAFT and SAFT_CF reconstructions with measured signed delays near the wire.
% No delay multiplier is applied to the measured shifts. RF center overrides
% also change the source of the measured shifts. These are in-frame estimates.
% BackgroundOffsets=[60 90] means +/-60 through +/-90 A-lines, inclusive.
% BackgroundHalfDepth=36 means +/-36 samples (+/-0.30 mm).
arguments
    frame (1,1) double {mustBeInteger,mustBePositive} = 250
    options.DelayMultiplier (1,1) double {mustBeFinite,mustBeNonnegative} = 1.5
    options.MaxNeighborsPerSide (1,1) double {mustBeInteger,mustBePositive} = 250
    options.RFCenterLine (1,1) double {mustBeInteger,mustBeNonnegative} = 0
    options.RFCenterSample (1,1) double {mustBeInteger,mustBeNonnegative} = 0
    options.RFHalfWindow (1,1) double {mustBeInteger,mustBePositive} = 60
    options.SaveEnvelopes (1,1) logical = true
    options.BackgroundOffsets (1,2) double {mustBeInteger,mustBePositive} = [60 90]
    options.BackgroundHalfDepth (1,1) double {mustBeInteger,mustBePositive} = 36
    options.DataFolder (1,1) string = "C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai"
end
here = fileparts(mfilename('fullpath'));
cfg = options;
cfg.Frame = frame;
% Each depth uses at least one neighbor on each side of the center line.
% MaxNeighborsPerSide=5 limits each depth to at most 11 contributing lines.
cfg.fileID = '112221';
cfg.inputFile = fullfile(cfg.DataFolder,[cfg.fileID 'PAUS.bin']);
cfg.reader = which('ReadFilePAUS');
cfg.beamformer = which('PA_SAFT');
assert(~isempty(cfg.reader),'Add the folder containing ReadFilePAUS.m to the MATLAB path.');
assert(strcmpi(cfg.beamformer,fullfile(here,'PA_SAFT.m')), ...
    'Run from Taylor_SAFT so the local PA_SAFT helper is used.');
cfg.radius_mm = 6.2;
cfg.focalDepth_mm = 15;
cfg.soundSpeed_m_s = 1500;
cfg.fs_Hz = 180e6;
cfg.lines = 1000;
cfg.depthSamples = 2500;
cfg.dz_mm = 1000*cfg.soundSpeed_m_s/cfg.fs_Hz;
cfg.dTheta = 2*pi/cfg.lines;
cfg.filterOrder = 260;
cfg.passband_Hz = [9 22.5]*1e6;
cfg.roiHalfWidth = 50;
cfg.roiHalfDepth = 50;
assert(cfg.BackgroundOffsets(1)>cfg.roiHalfWidth && ...
    cfg.BackgroundOffsets(1)<cfg.BackgroundOffsets(2) && cfg.BackgroundOffsets(2)<cfg.lines/2, ...
    'BackgroundOffsets must increase, start beyond the wire ROI and end below half a turn.');
cfg.displayRange_dB = 45;
cfg.methodNames = ["Original","SAFT","SAFT_CF","Ideal_SAFT","Ideal_SAFT_CF"];
cfg.matlabVersion = version;
inputInfo = dir(cfg.inputFile);
bytesPerFrame = 2*8192*cfg.lines;
assert(isscalar(inputInfo) && mod(inputInfo.bytes,bytesPerFrame)==0 && ...
    frame<=inputInfo.bytes/bytesPerFrame,'Check the binary file and frame range.');
cfg.inputBytes = inputInfo.bytes;
cfg.inputModified = inputInfo.date;

% Never scale an already scaled delay table when running another parameter set.
source = load(fullfile(here,'SAFT_param.mat'),'SAFT_param');
p = source.SAFT_param;
assert(abs(p.dr-cfg.dz_mm)<1e-10 && p.Nez<cfg.depthSamples,'Check SAFT depth calibration.');
% Select rows before widening the aperture. Both added neighbors use the
% center RF sample, overriding even nonzero delays in previously unused slots.
addedPair = p.N_saft(:)==1;
p.time_delay(addedPair,1) = 0;
p.N_saft = max(p.N_saft,2);
cfg.addedPairRows = find(addedPair);
cfg.addedPairDelaySamples = 0;
fprintf('Added one zero-delay neighbor per side at %d depths.\n',nnz(addedPair));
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
assert(cfg.RFCenterLine<=cfg.lines && (cfg.RFCenterSample==0 || ...
    ismember(cfg.RFCenterSample,cfg.validDepth)), 'RF center outside the valid lines or depth gate.');
edges = cfg.passband_Hz/(cfg.fs_Hz/2);
kernel = fir2(cfg.filterOrder,[0 edges(1) edges(1) edges(2) edges(2) 1],[0 0 1 1 0 0]);

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
runDir = fullfile(here,'wire_phantom_linear',sprintf('frame%03d_%s_delay%g_cap%d', ...
    frame,stamp,cfg.DelayMultiplier,max(p.N_saft)-1));
[ok,msg,id] = mkdir(runDir);
assert(ok && isempty(id),'Cannot create a new run folder: %s',msg);
if cfg.SaveEnvelopes
    mkdir(fullfile(runDir,'envelopes'));
end
fprintf('Output folder: %s\n',runDir);
copyfile([mfilename('fullpath') '.m'],fullfile(runDir,'run_wirephantom_SAFT_single.m.txt'));
save(fullfile(runDir,'settings.mat'),'cfg','p','kernel');

metrics = cell(1,numel(cfg.methodNames));
profiles = cell(size(metrics));
centroidInfo.frameNumbers = frame;
peakFields = {'raw','saft','saftcf','idealSaft','idealSaftcf'};
acquisition = ReadFilePAUS(char(cfg.DataFolder),frame,cfg.fileID);
rf = acquisition{1}(1:cfg.depthSamples,:).';
clear acquisition
rf(:,1:200) = 0;
% Keep the existing RF compensation and scale of each PA_SAFT branch.
% Skip PA_reconstruction and all post-log normalization for measurements.
[original,saft,saftCF] = PA_SAFT(rf,p);
envelopes = {linearEnvelope(original,kernel),linearEnvelope(saft,kernel), ...
    linearEnvelope(saftCF,kernel)};
clear original saft saftCF
[rawLine,rawSample] = findPeak(envelopes{1},cfg.validDepth);
offsets = (-cfg.roiHalfWidth:cfg.roiHalfWidth)';
rows = mod(rawLine-1+offsets,cfg.lines)+1; % circular angular axis
cols = intersect(rawSample+(-cfg.roiHalfDepth:cfg.roiHalfDepth),cfg.validDepth);
% Define the same two background regions for every reconstruction.
side = sideRegions(rawLine,rawSample,cfg);
if side.clipped
    warning('Side regions clipped to the valid depth range for frame %d.',frame);
end
for m = 1:numel(cfg.methodNames)
    if m==4
        % Freeze the calibration once, from the CURRENT SAFT-CF wire peak.
        rfView = apertureRF(rf,p,cfg,centroidInfo.saftcf(1),centroidInfo.saftcf(2));
        [ideal,idealCF,idealBeamforming] = beamformIdeal(rf,p,rfView,cfg);
        envelopes{4} = linearEnvelope(ideal,kernel);
        envelopes{5} = linearEnvelope(idealCF,kernel);
        clear ideal idealCF
        if ~ismember(rfView.centerLine,rows) || ~ismember(rfView.centerSample,cols)
            warning('Manual delay reference is outside the wire ROI. Check the calibration location.');
        end
    end
    [metrics{m},profiles{m}] = measureWire(envelopes{m},rows,cols, ...
        offsets,frame,cfg.methodNames(m),cfg,side);
    centroidInfo.(peakFields{m})(1,:) = [metrics{m}.PeakLine metrics{m}.PeakSample];
end
[peaks69,rfView.rf69] = measurePositivePeaks69(rf,rfView,cfg);
clear rf
% Regrid a wire-centered Cartesian detail on the same scale for all methods.
% Local axes are tangential and radial at the raw wire peak.
detailAxis = linspace(-2.5,2.5,251);
[u,v] = meshgrid(detailAxis);
rCenter = cfg.radius_mm+rawSample*cfg.dz_mm;
angleQuery = mod(rawLine-1+atan2(u,rCenter+v)/cfg.dTheta,cfg.lines)+1;
depthQuery = (hypot(u,rCenter+v)-cfg.radius_mm)/cfg.dz_mm;
for m = 1:numel(envelopes)
    padded = [envelopes{m}; envelopes{m}(1,:)];
    profiles{m}.detail = single(interp2(padded,depthQuery,angleQuery,'linear',0));
    profiles{m}.detailAxis_mm = detailAxis;
end
if cfg.SaveEnvelopes
    % Single precision on disk only. Metrics use the double arrays above.
    envRaw = single(envelopes{1});
    envSAFT = single(envelopes{2});
    envSAFTCF = single(envelopes{3});
    envIdealSAFT = single(envelopes{4});
    envIdealSAFTCF = single(envelopes{5});
    save(fullfile(runDir,'envelopes',sprintf('linear_%s_%03d.mat',cfg.fileID,frame)), ...
        'frame','envRaw','envSAFT','envSAFTCF','envIdealSAFT','envIdealSAFTCF','-v6');
end

measurements = struct2table(vertcat(metrics{:}));
measurements.WidthReduction_pct = 100*(1-measurements.FWHM_mm/measurements.FWHM_mm(1));
measurements.SNRgain2D_dB = measurements.SNR2D_dB-measurements.SNR2D_dB(1);
measurements.ContrastGain2D_dB = measurements.Contrast2D_dB-measurements.Contrast2D_dB(1);
% Pair each measured-delay reconstruction with its matching baseline.
current = measurements(2:3,:);
trial = measurements(4:5,:);
comparison = table(current.Method,trial.Method,current.FWHM_mm,trial.FWHM_mm, ...
    100*(1-trial.FWHM_mm./current.FWHM_mm),current.SNR2D_dB,trial.SNR2D_dB, ...
    trial.SNR2D_dB-current.SNR2D_dB,current.Contrast2D_dB,trial.Contrast2D_dB, ...
    trial.Contrast2D_dB-current.Contrast2D_dB, ...
    'VariableNames',{'Current','Ideal','CurrentWidth_mm','IdealWidth_mm', ...
    'WidthReduction_pct','CurrentSNR_dB','IdealSNR_dB','SNRgain_dB', ...
    'CurrentContrast_dB','IdealContrast_dB','ContrastGain_dB'});
results = struct('settings',cfg,'measurements',measurements, ...
    'centroidInfo',centroidInfo,'profiles',{profiles},'rfView',rfView, ...
    'idealBeamforming',idealBeamforming,'comparison',comparison);
results.positivePeaks69 = peaks69;
disp(measurements(:,{'Frame','Method','Depth_mm','FWHM_mm','FitR2','SNR2D_dB','Contrast2D_dB'}));
disp(comparison(:,{'Current','WidthReduction_pct','SNRgain_dB','ContrastGain_dB'}));
writetable(measurements,fullfile(runDir,'measurements.csv'));
writetable(comparison,fullfile(runDir,'ideal_comparison.csv'));
writetable(rfView.ideal.table,fullfile(runDir,'ideal_delays.csv'));
writetable(peaks69,fullfile(runDir,'positive_peaks_69.csv'));
save(fullfile(runDir,'results.mat'),'results','-v7');
plotFrame(envelopes,profiles,measurements,cfg,runDir,1:3);
plotFrame(envelopes,profiles,measurements,cfg,runDir,[2 4 3 5]);
plotApertureRF(rfView,cfg,runDir);
plotDelayComparison(rfView,cfg,runDir);
plotPositivePeaks69(peaks69,rfView,cfg,runDir);
end

function [plain,weighted,info] = beamformIdeal(rf,p,v,cfg)
% One set of shifts estimated on the wire. Apply by SIGNED offset to all
% angular positions (including the background), without per-pixel fitting.
% Extend the RF window by half an FIR length on each side so the filter
% does not see a delay transition inside the window used for fitting.
z = (p.Nsz+1:p.Nez)';
guard = cfg.filterOrder/2;
band = z>=v.samples(1)-guard & z<=v.samples(end)+guard;
n = double(p.N_saft(:))-1;
m = max(n);
offsets = -m:m;
active = abs(offsets)<=n;
shifts = nan(numel(z),numel(offsets));
shifts(:,m+1) = 0;
measured = false(size(shifts));
for d = offsets(offsets~=0)
    col = m+1+d;
    use = active(:,col);
    % Current (scaled) integer lookups outside the calibrated region and
    % for offsets without a usable empirical measurement.
    shifts(use,col) = round(z(use)+p.time_delay(use,abs(d)))-z(use);
    if abs(d)<v.N_saft
        empirical = v.ideal.shiftSamples(v.N_saft+d);
        replace = use & band & z+empirical>200 & z+empirical<=size(rf,2);
        shifts(replace,col) = empirical;
        measured(replace,col) = true;
    end
end
targetRow = v.centerSample-p.Nsz;
assert(isequal(shifts(targetRow,active(targetRow,:)).',v.ideal.shiftSamples), ...
    'Measured shifts do not match the target aperture.');
info.outputSamples = z;
info.offsets = offsets;
info.shiftSamples = shifts;
info.measuredMask = measured;
info.depthBandSamples = [min(z(band)) max(z(band))];
info.filterGuardSamples = guard;
info.activeCount = 2*n+1;
info.measuredNeighborCount = sum(measured,2);
info.rule = v.ideal.rule;
info.center = [v.centerLine v.centerSample];

% Same accumulation order as PA_SAFT, preserving circular wraparound.
% Separate wrapped source lines so that summation follows source index.
summed = rf;
powerSum = abs(rf).^2;
nLines = size(rf,1);
for pass = 1:4
    if pass==1 || pass==3, ds = 1:m; else, ds = -m:-1; end
    for d = ds
        col = m+1+d;
        use = active(:,col);
        out = z(use);
        src = out+shifts(use,col);
        switch pass
            case 1, target = nLines-d+1:nLines;
            case 2, target = 1-d:nLines;
            case 3, target = 1:nLines-d;
            case 4, target = 1:-d;
        end
        a = rf(mod(target-1+d,nLines)+1,src);
        summed(target,out) = summed(target,out)+a;
        powerSum(target,out) = powerSum(target,out)+abs(a).^2;
    end
end
count = info.activeCount.';
cf = abs(summed(:,z)).^2./(powerSum(:,z).*count);
cf(~isfinite(cf)) = 0;
plain = rf;
plain(:,z) = summed(:,z)./count;
weighted = rf;
weighted(:,z) = plain(:,z).*cf;
% Direct check against the traces plotted at the SAFT-CF peak.
picked = v.ideal.after(:,v.samples==v.centerSample);
info.centerMeanRF = plain(v.centerLine,v.centerSample);
info.centerCF = cf(v.centerLine,targetRow);
info.centerWeightedRF = weighted(v.centerLine,v.centerSample);
assert(abs(info.centerMeanRF-mean(picked))<1e-12, ...
    'Ideal RF center does not match the displayed delayed traces.');

% Match PA_SAFT compensation, independent RF scaling and depth gating.
scale = reshape(p.amp_norm,1,[]);
plain(:,z) = plain(:,z)./scale;
weighted(:,z) = weighted(:,z)./scale;
info.normalization = [max(abs(plain(:))) max(abs(weighted(:)))];
plain = plain/info.normalization(1);
weighted = weighted/info.normalization(2);
outside = [1:p.Nsz p.Nez:size(rf,2)];
plain(:,outside) = 0;
weighted(:,outside) = 0;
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
% Pool all pixels from the same two side regions in each reconstruction.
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
q = struct('roi',roi,'lines',rows,'samples',cols,'offsets',offsets, ...
    'lateral_mm',offsets*pitch,'profile',profile,'fitCurve',fitCurve, ...
    'fitCoefficients',coeffvalues(model),'trace',env(line,cfg.validDepth).','background2D',side);
end

function plotFrame(env,profiles,T,cfg,runDir,order)
side = profiles{1}.background2D;
span = min(cfg.lines/2-1,cfg.BackgroundOffsets(2)+10);
offsets = -span:span;
lines = mod(side.referenceLine-1+offsets,cfg.lines)+1;
halfDepth = max(120,cfg.BackgroundHalfDepth+8);
cols = intersect(side.referenceSample+(-halfDepth:halfDepth),cfg.validDepth);
names = ["Original","Current SAFT","Current SAFT-CF","Ideal SAFT","Ideal SAFT-CF"];
n = numel(order);
if n==4
    caption = 'Current and ideal delays  |  Same wire and background regions';
    file = sprintf('ideal_comparison_%03d.png',cfg.Frame);
else
    caption = sprintf('Fixed 2D background    |    Delay multiplier %g',cfg.DelayMultiplier);
    file = sprintf('frame_%03d.png',cfg.Frame);
end
fig = figure('Name',caption,'Color','w','Position',[30 45 410*n+90 940]);
layout = tiledlayout(fig,3,n,'Padding','compact','TileSpacing','compact');
title(layout,sprintf('Frame %d    |    %s',cfg.Frame,caption));
for j = 1:n
    m = order(j);
    p = profiles{m};
    peak = T.PeakEnvelope(m);
    ax = nexttile(layout,j);
    db = 20*log10(max(env{m}(lines,cols).'/peak,eps));
    imagesc(ax,offsets,cols*cfg.dz_mm,db,[-60 0]);
    colormap(ax,gray(256)); hold(ax,'on');
    for x = [-cfg.BackgroundOffsets(2) cfg.BackgroundOffsets(1)]
        rect = [x-0.5 (side.samples(1)-0.5)*cfg.dz_mm numel(side.left) numel(side.samples)*cfg.dz_mm];
        rectangle(ax,'Position',rect,'EdgeColor',[0.05 0.97 0.91],'LineWidth',1.6);
    end
    peakOffset = mod(T.PeakLine(m)-side.referenceLine+cfg.lines/2,cfg.lines)-cfg.lines/2;
    plot(ax,peakOffset,T.Depth_mm(m),'+','Color',[1 .38 .02],'MarkerSize',10,'LineWidth',1.7);
    title(ax,names(m)); xlabel(ax,'A-line offset from Original peak');
    if j==1, ylabel(ax,'Acoustic depth (mm)'); end
    if j==n, cb=colorbar(ax); cb.Label.String='Relative amplitude (dB)'; end

    ax = nexttile(layout,n+j);
    img = double(p.detail);
    imagesc(ax,p.detailAxis_mm,p.detailAxis_mm,20*log10(max(img/max(img(:)),eps)),[-cfg.displayRange_dB 0]);
    colormap(ax,hot(256)); axis(ax,'image','xy');
    title(ax,sprintf('SNR %.2f dB    |    Contrast %.2f dB',T.SNR2D_dB(m),T.Contrast2D_dB(m)));
    xlabel(ax,'Tangential offset (mm)');
    if j==1, ylabel(ax,'Radial offset (mm)'); end
    if j==n, cb=colorbar(ax); cb.Label.String='Relative amplitude (dB)'; end

    ax = nexttile(layout,2*n+j);
    plot(ax,p.lateral_mm,p.profile/peak,'.','MarkerSize',10,'Color',[.08 .32 .64]);
    hold(ax,'on');
    x = linspace(-cfg.roiHalfWidth,cfg.roiHalfWidth,1001);
    c = p.fitCoefficients;
    plot(ax,x*T.Pitch_mm(m),c(1)*exp(-((x-c(2))/c(3)).^2),'Color',[.85 .31 .05],'LineWidth',1.7);
    xlim(ax,[-4 4]); ylim(ax,[0 max(1.15,c(1)*1.06)]); grid(ax,'on');
    title(ax,sprintf('FWHM %.3f mm    |    R^2 %.3f',T.FWHM_mm(m),T.FitR2(m)));
    xlabel(ax,'Lateral distance (mm)');
    if j==1
        ylabel(ax,'Relative envelope');
        legend(ax,{'Measured','Gaussian fit'},'Location','northeast','Box','off');
    end
end
exportgraphics(fig,fullfile(runDir,file),'Resolution',160);
end

function v = apertureRF(rf,p,cfg,line,sample)
% Capture signed input RF before summation, compensation, filtering or CF.
v.autoCenter = [line sample];
v.centerSource = 'SAFT-CF peak';
if cfg.RFCenterLine>0 || cfg.RFCenterSample>0
    v.centerSource = 'Manual override';
end
if cfg.RFCenterLine>0, line = cfg.RFCenterLine; end
if cfg.RFCenterSample>0, sample = cfg.RFCenterSample; end
v.centerLine = line;
v.centerSample = sample;
v.N_saft = double(p.N_saft(sample-p.Nsz));
n = v.N_saft-1;
v.offsets = (-n:n)';
v.lines = mod(line-1+v.offsets,cfg.lines)+1;
w = min(cfg.RFHalfWindow,cfg.depthSamples);
v.samples = max(cfg.validDepth(1),sample-w):min(cfg.validDepth(end),sample+w);
v.time_us = (v.samples-sample)*1e6/cfg.fs_Hz;
v.before = rf(v.lines,v.samples);
% Context for the undelayed display only. Keep the beamforming rows intact.
v.extraOffsets = [-n-2; -n-1; n+1; n+2];
v.extraLines = mod(line-1+v.extraOffsets,cfg.lines)+1;
v.extraBefore = rf(v.extraLines,v.samples);
v.after = nan(size(v.before));
v.sourceSamples = nan(size(v.before));
v.delaySamples = nan(size(v.before));
% The line list is fixed at the selected depth. Recompute active membership
% and the rounded RF lookup at every output depth exactly as in PA_SAFT.
rows = v.samples-p.Nsz;
v.active = abs(v.offsets)<reshape(double(p.N_saft(rows)),1,[]);
for k = 1:numel(v.lines)
    mask = v.active(k,:);
    d = abs(v.offsets(k));
    delay = zeros(1,nnz(mask));
    if d>0, delay = p.time_delay(rows(mask),d).'; end
    src = max(1,round(v.samples(mask)+delay));
    v.delaySamples(k,mask) = delay;
    v.sourceSamples(k,mask) = src;
    v.after(k,mask) = rf(v.lines(k),src);
end
v.shiftSamples = v.sourceSamples-v.samples;
v.centerShift = v.shiftSamples(:,v.samples==sample);
assert(isequal(v.before(n+1,:),v.after(n+1,:)) && all(isfinite(v.centerShift)));
v.ideal = idealRF(rf,v,cfg);
end

function a = idealRF(rf,v,cfg)
% Estimate one independent delay for each line in the aperture at the
% selected depth. Use the displayed signed RF window, without the four
% context lines. A positive shift reads LATER samples, as in PA_SAFT.
mid = v.N_saft;
if v.centerSample*cfg.dz_mm > cfg.focalDepth_mm
    a.rule = "maximum";
    [peak,idx] = max(v.before,[],2);
else
    a.rule = "minimum";
    [peak,idx] = min(v.before,[],2);
end
a.extremumSample = reshape(v.samples(idx),[],1);
a.extremumValue = peak;
a.referenceSample = a.extremumSample(mid);
a.shiftSamples = a.extremumSample-a.referenceSample;
a.shift_ns = a.shiftSamples*(1e9/cfg.fs_Hz);
a.tieCount = sum(v.before==peak,2);
a.atWindowEdge = idx==1 | idx==numel(v.samples);
% ReadFilePAUS maps uint16 codes 0 and 65535 to these two limits.
a.atADCLimit = peak<=-1 | peak>=1-1/32768;

% Evaluate the shifted trace from the original RF, including samples beyond
% the display window. Never wrap a waveform or insert artificial zeroes.
a.sourceSamples = v.samples+a.shiftSamples;
valid = a.sourceSamples>200 & a.sourceSamples<=size(rf,2);
a.sourceSamples(~valid) = NaN;
a.after = nan(size(v.before));
for k = 1:numel(v.lines)
    a.after(k,valid(k,:)) = rf(v.lines(k),a.sourceSamples(k,valid(k,:)));
end
assert(isequal(a.after(mid,:),v.before(mid,:)) && ...
    isequal(a.after(:,v.samples==a.referenceSample),peak), ...
    'Extremum alignment failed. Check the delay sign and source indices.');
a.table = table(v.lines,v.offsets,repmat(a.rule,size(v.lines)),a.extremumSample,peak, ...
    repmat(a.referenceSample,size(v.lines)),v.centerShift,a.shiftSamples,a.shift_ns, ...
    a.shiftSamples-v.centerShift,a.tieCount,a.atADCLimit,a.atWindowEdge, ...
    'VariableNames',{'ALine','Offset','Rule','ExtremumSample','SignedRF', ...
    'ReferenceSample','SAFTShift_samples','IdealShift_samples','IdealShift_ns', ...
    'IdealMinusSAFT_samples','TieCount','AtADCLimit','AtWindowEdge'});
fprintf('Ideal RF alignment using the %s on line %d at sample %d.\n', ...
    char(a.rule),v.centerLine,a.referenceSample);
if any(a.tieCount>1 | a.atADCLimit | a.atWindowEdge)
    fprintf('Inspect ideal_delays.csv. Tied picks %d, ADC limits %d, edge picks %d.\n', ...
        nnz(a.tieCount>1),nnz(a.atADCLimit),nnz(a.atWindowEdge));
end
end

function [peaks,window] = measurePositivePeaks69(rf,v,cfg)
% Always measure the positive lobe of undelayed RF, even when idealRF
% uses a negative minimum. The 69-line span is independent of N_saft.
offset = (-34:34)';
line = mod(v.centerLine-1+offset,cfg.lines)+1;
window = rf(line,v.samples);
[amp,k] = max(window,[],2);  % first occurrence of a tied maximum
sample = reshape(v.samples(k),[],1);
missing = amp<=0;
amp(missing) = NaN;
sample(missing) = NaN;
peaks = table(repmat(cfg.Frame,size(line)),line,offset,amp,sample, ...
    sample*cfg.dz_mm,(sample-v.centerSample)*(1e9/cfg.fs_Hz), ...
    abs(offset)<v.N_saft,sum(window==amp,2),amp>=1-1/32768, ...
    ~missing & (k==1 | k==numel(v.samples)), ...
    'VariableNames',{'Frame','ALine','Offset','MaxPositiveRF','PeakSample', ...
    'PeakDepth_mm','TimeOffset_ns','InAperture','TieCount','AtADCLimit','AtWindowEdge'});
fprintf('69-line positive RF peaks, samples %d-%d. Missing %d, tied %d, ADC limits %d, edge picks %d.\n', ...
    v.samples(1),v.samples(end),nnz(missing),nnz(peaks.TieCount>1), ...
    nnz(peaks.AtADCLimit),nnz(peaks.AtWindowEdge));
end

function plotPositivePeaks69(t,v,cfg,runDir)
x = t.Offset;
y = t.MaxPositiveRF;
blue = [.06 .33 .61];
orange = [.89 .30 .04];
fig = figure('Name','Positive RF peaks across 69 A-lines','Color','w','Position',[60 60 1180 760]);
layout = tiledlayout(fig,2,1,'Padding','compact','TileSpacing','compact');
title(layout,sprintf('Frame %d   |   %s   |   A-line %d   |   Sample %d (%.3f mm)', ...
    cfg.Frame,v.centerSource,v.centerLine,v.centerSample,v.centerSample*cfg.dz_mm));
ax = nexttile(layout); hold(ax,'on');
top = 1.12*max([y(isfinite(y));1/32768]);
half = v.N_saft-0.5;
patch(ax,half*[-1 1 1 -1],[0 0 top top],[.90 .94 .98],'EdgeColor','none', ...
    'DisplayName','SAFT aperture at selected depth');
plot(ax,x,y,'-o','LineWidth',1.5,'MarkerSize',4,'Color',blue,'MarkerFaceColor',blue, ...
    'DisplayName','Positive maximum');
plot(ax,0,y(x==0),'o','MarkerSize',8,'MarkerFaceColor',orange,'MarkerEdgeColor','w', ...
    'DisplayName',sprintf('Center (line %d)',v.centerLine));
flag = t.AtADCLimit | t.AtWindowEdge;
if any(flag)
    plot(ax,x(flag),y(flag),'ks','MarkerSize',11,'LineWidth',1.5,'DisplayName','ADC limit or window edge');
end
ylim(ax,[0 top]); grid(ax,'on'); ax.GridAlpha = .12;
ylabel(ax,'Peak positive RF amplitude');
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off');

axRF = nexttile(layout);
limit = max(max(abs(v.rf69(:))),1/32768);
imagesc(axRF,x,v.samples,v.rf69.',[-limit limit]); hold(axRF,'on');
colormap(axRF,interp1([0 .5 1],[.04 .23 .55;1 1 1;.78 .11 .05],linspace(0,1,257)));
cb = colorbar(axRF); cb.Label.String = 'Signed RF amplitude';
xline(axRF,0,'--','Color',orange,'LineWidth',1.2);
plot(axRF,x,t.PeakSample,'ko','MarkerSize',5,'LineWidth',1);
title(axRF,'Undelayed RF with positive maxima marked by circles');
ylabel(axRF,'RF sample'); xlabel(axRF,sprintf('A-line offset from line %d',v.centerLine));
for a = [ax axRF]
    xlim(a,[-34.5 34.5]); xticks(a,[-34 -30:5:30 34]); a.FontSize = 11;
end
linkaxes([ax axRF],'x');
exportgraphics(fig,fullfile(runDir,sprintf('positive_peaks_69_%03d.png',cfg.Frame)),'Resolution',160);
end

function plotApertureRF(v,cfg,runDir)
% A common gain and vertical baselines make the three views comparable.
count = numel(v.lines);
mid = v.N_saft;
a = v.ideal;
fig = figure('Name','SAFT input RF','Color','w','Position',[20 40 1740 max(695,25*(count+4)+290)]);
layout = tiledlayout(fig,4,3,'TileSpacing','compact','Padding','compact');
title(layout,{sprintf('Frame %d   |   %s   |   A-line %d   |   Sample %d (%.3f mm)   |   N_{saft} = %d   |   %d active A-lines', ...
    cfg.Frame,v.centerSource,v.centerLine,v.centerSample,v.centerSample*cfg.dz_mm,mid,count), ...
    sprintf('Orange = center   |   Green = extra lines   |   Circles = RF %s   |   Dashed line = reference sample %d', ...
    char(a.rule),a.referenceSample)});
gain = max([abs(v.before(:));abs(v.extraBefore(:));abs(v.after(v.active));abs(a.after(isfinite(a.after)));eps]);
extraColor = [0.02 0.52 0.37];
color = [0.08 0.34 0.62];
center = [0.88 0.27 0.04];
refTime = (a.referenceSample-v.centerSample)*1e6/cfg.fs_Hz;
pickTime = (a.extremumSample-v.centerSample)*1e6/cfg.fs_Hz;
labels = ["Original RF (two extra lines per side)","Current SAFT delays","Ideal delays from RF "+a.rule];
for j = 1:3
    if j==1
        traces = [v.extraBefore(1:2,:); v.before; v.extraBefore(3:4,:)];
        ticks = compose('%d',[v.extraLines(1:2);v.lines;v.extraLines(3:4)]);
        offsets = [v.extraOffsets(1:2);v.offsets;v.extraOffsets(3:4)];
    elseif j==2
        traces = v.after;
        offsets = v.offsets;
        ticks = compose('%d  (%+d)',v.lines,v.centerShift);
    else
        traces = a.after;
        offsets = v.offsets;
        ticks = compose('%d  (%+d)',v.lines,a.shiftSamples);
    end
    ax = nexttile(layout,j,[3 1]); hold(ax,'on');
    xline(ax,refTime,'--','Color',[.35 .35 .35]);
    pos = mid-offsets;
    extra = abs(offsets)>=mid;
    for k=1:numel(offsets)
        c = color; width = 1;
        if extra(k), c = extraColor; end
        if offsets(k)==0, c = center; width = 1.8; end
        plot(ax,v.time_us,pos(k)+0.47*traces(k,:)/gain,'Color',c,'LineWidth',width);
    end
    if j~=2
        markerTime = pickTime;
        if j==3, markerTime(:) = refTime; end
        plot(ax,markerTime,mid-v.offsets+0.47*a.extremumValue/gain,'o', ...
            'MarkerSize',4,'MarkerEdgeColor',[.12 .18 .23],'MarkerFaceColor','w');
    end
    set(ax,'YTick',flipud(pos),'YTickLabel',flipud(ticks),'XTickLabel',[]);
    xlim(ax,v.time_us([1 end])); ylim(ax,[-1.55 count+2.55]); grid(ax,'on'); ax.GridAlpha=0.09;
    title(ax,labels(j));
    if j==1, ylabel(ax,'A-line number'); else, ylabel(ax,'A-line (sample shift at selected depth)'); end
    ax = nexttile(layout,9+j); hold(ax,'on');
    xline(ax,refTime,'--','Color',[.35 .35 .35]);
    if j==1
        plot(ax,v.time_us,traces(extra,:).','Color',extraColor,'LineWidth',0.9);
    end
    plot(ax,v.time_us,traces(offsets~=0 & ~extra,:).','Color',[.60 .75 .86],'LineWidth',0.7);
    plot(ax,v.time_us,traces(offsets==0,:),'Color',center,'LineWidth',1.6);
    xlim(ax,v.time_us([1 end])); ylim(ax,1.05*[-gain gain]); grid(ax,'on'); ax.GridAlpha=0.12;
    ylabel(ax,'Signed RF'); xlabel(ax,'Time relative to selected sample (\mus)');
end
exportgraphics(fig,fullfile(runDir,sprintf('rf_delays_%03d.png',cfg.Frame)),'Resolution',150);
end

function plotDelayComparison(v,cfg,runDir)
a = v.ideal;
fig = figure('Name','Measured and applied delays','Color','w','Position',[65 80 950 490]);
ax = axes(fig); hold(ax,'on');
yline(ax,0,':','HandleVisibility','off');
plot(ax,v.offsets,v.centerShift,'-o','Color',[.08 .34 .62], ...
    'LineWidth',1.6,'DisplayName','Current SAFT');
plot(ax,v.offsets,a.shiftSamples,'--s','Color',[.85 .30 .05], ...
    'LineWidth',1.6,'DisplayName',"Ideal from RF "+a.rule);
flag = a.tieCount>1 | a.atADCLimit | a.atWindowEdge;
if any(flag)
    plot(ax,v.offsets(flag),a.shiftSamples(flag),'ko','MarkerSize',11, ...
        'LineWidth',1.4,'DisplayName','Tied, clipped or at edge');
end
grid(ax,'on'); ax.GridAlpha = 0.14; ax.FontSize = 12;
if numel(v.offsets)<=17, xticks(ax,v.offsets); end
xlim(ax,[v.offsets(1)-0.4 v.offsets(end)+0.4]);
xlabel(ax,sprintf('A-line offset from line %d',v.centerLine));
ylabel(ax,'RF lookup shift (samples)');
title(ax,sprintf('Frame %d    |    %.3f mm    |    One sample = %.3f ns', ...
    cfg.Frame,v.centerSample*cfg.dz_mm,1e9/cfg.fs_Hz));
legend(ax,'Location','best','Box','off');
exportgraphics(fig,fullfile(runDir,sprintf('delay_comparison_%03d.png',cfg.Frame)),'Resolution',150);
end
