function [results, runDir] = run_wirephantom_SAFT_linear(options)
% Six-way comparison with axial envelope FWHM as the primary outcome
%   [R,folder] = run_wirephantom_SAFT_linear(CompareAxial=true); % 50:10:300
%   run_wirephantom_SAFT_linear(CompareAxial=true,Frames=50:300)
%   run_wirephantom_SAFT_linear(AxialRun=folder)   % regenerate plots from saved data
% Conventional PA, geometric SAFT-CF (1x), Peak50-CF, and Peak50-CF
% preceded by a taper alone or regularized inversion (A 0.005, B 0.015).
% All six use the same final 5-20 MHz filter and calibrated envelope gain.
% SaveEnvelopes writes full linear images. RenderFrames saves comparisons.
% See local function compare_wirephantom_axial for calibration files and measurements.
%
% Default: uncompensated conventional PA, geometric SAFT (1x), and Peak50.
%   [R,folder] = run_wirephantom_SAFT_linear;  % all 251 frames, 50:300
%   run_wirephantom_SAFT_linear(Frames=[50 153 280],RenderFrames=false)
%   run_wirephantom_SAFT_linear(UseCF=true)    % CF on both SAFT averages
% No depth compensation or independent peak scaling. The display reference
% is the maximum averaged/selected envelope over all valid samples, lines,
% methods and requested frames. Only displayed images clip at -45 dB.
% R.depthData contains one row per frame and three method columns. The
% wire region in frames/frame_NNN.mat stores linear rf, env, rfSum, envSum,
% envNormalized and envDB [A-line offset x sample x method]. SaveEnvelopes
% also writes full gated RF and linear envelopes in single precision
% (~10.1 GB for 251 frames). Set SaveEnvelopes=false for compact ROI files.
% The original Gaussian FWHM and background statistics use linear values.
% SNR and contrast are dB differences using the same global reference.
%
% Historical compensated modes are explicit and use their original settings.
%   run_wirephantom_SAFT_linear(LegacyIdeal=true)  % original ideal-delay sweep
% Compare nine SAFT apertures and delays, with and without CF:
%   [R,folder] = run_wirephantom_SAFT_linear(CompareApertures=true);
%   run_wirephantom_SAFT_linear(CompareApertures=true,Frames=[60 158 270])
%   run_wirephantom_SAFT_linear(ComparisonRun=folder)  % resume or replot
% This mode screens all 370 frames of 112221PAUS.bin. Frames limits scoring.
% It uses the frozen wire settings and the same calibration_251 tables as
% the earlier elastography comparison. It saves linear ROI envelopes.
% ValidateApertures=true also refits six tables with each test depth held out
% on the original 50:300 sweep. Both directions at a repeated depth stay together.
% See prepareWireComparison for the required calibration and reference folders.
% The following notes apply only to LegacyIdeal=true.
%
% Original ideal-delay workflow, SAFT-CF-centered RF and per-frame images.
% SaveEnvelopes=false skips full polar envelopes (about 12.55 GB for 251 frames).
% RenderFrames=false defers per-frame PNGs while retaining frame data.
% Run from Taylor_SAFT. Each call writes a separate wire_phantom_linear run.
% [results, folder] = run_wirephantom_SAFT_linear;
% Originally center-only depths now average three aligned samples before CF.
% Quick trial: run_wirephantom_SAFT_linear(LegacyIdeal=true,DelayMultiplier=1.2, ...
%     MaxNeighborsPerSide=12, Frames=[50 160 300], SaveEnvelopes=false)
% Reconstruct Original, SAFT, SAFT_CF, Ideal_SAFT and Ideal_SAFT_CF.
% Use the current SAFT_CF peak as the common depth and center for the
% signed-delay comparison and the 69 undelayed RF measurements (-34:34).
% Peaks are positive maxima. Delay picks use minima through 15 mm and
% maxima beyond. Only the measured active aperture calibrates the images.
% Results include positive_peaks_69.csv, ideal_delays.csv, depth_data.mat,
% performance_ideal.png, positive_peaks_69_by_depth.png and delay maps.
% results.depthData matrices are frame x offset, with column 35 at center.
% RenderFrames=false still writes frame MAT files and all summary plots.
% SNR_dB and Contrast_dB keep the axial threshold method. SNR2D_dB and
% Contrast2D_dB use two fixed side regions at the Original peak depth.
% BackgroundOffsets=[60 90] means +/-60 through +/-90 A-lines, inclusive.
% BackgroundHalfDepth=36 means +/-36 samples (+/-0.30 mm).
arguments
    options.AxialRun (1,1) string = ""
    options.CompareAxial (1,1) logical = false
    options.LegacyIdeal (1,1) logical = false
    options.UseCF (1,1) logical = false
    options.CompareApertures (1,1) logical = false
    options.ValidateApertures (1,1) logical = true
    options.ComparisonRun (1,1) string = ""
    options.DelayMultiplier (1,:) double {mustBeFinite,mustBeNonnegative} = zeros(1,0)
    options.MaxNeighborsPerSide (1,1) double {mustBeInteger,mustBePositive} = 250
    options.Frames (1,:) double {mustBeInteger,mustBePositive} = zeros(1,0)
    options.RenderFrames (1,1) logical = true
    options.RFHalfWindow (1,1) double {mustBeInteger,mustBePositive} = 60
    options.SaveEnvelopes (1,1) logical = true
    options.BackgroundOffsets (1,2) double {mustBeInteger,mustBePositive} = [60 90]
    options.BackgroundHalfDepth (1,1) double {mustBeInteger,mustBePositive} = 36
    options.DataFolder (1,1) string = "C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai"
end
here = fileparts(mfilename('fullpath'));
apertureMode = options.CompareApertures || strlength(options.ComparisonRun)>0;
if strlength(options.AxialRun)>0
    [results,runDir]=compare_wirephantom_axial(options.AxialRun);
    return
end
if options.CompareAxial
    assert(~apertureMode && ~options.LegacyIdeal && ~options.UseCF && ...
        isempty(options.DelayMultiplier) && options.MaxNeighborsPerSide==250, ...
        'CompareAxial uses fixed beamformers and cannot be combined with other modes.');
    if isempty(options.Frames), options.Frames=50:10:300; end
    [results,runDir]=compare_wirephantom_axial(here,options);
    return
end
assert(~(apertureMode && options.LegacyIdeal),'Choose a single comparison mode.');
if isempty(options.DelayMultiplier)
    options.DelayMultiplier = 1;
    if apertureMode || options.LegacyIdeal, options.DelayMultiplier = 1.5; end
end
assert(isscalar(options.DelayMultiplier),'Provide one delay multiplier.');
if apertureMode
    [results,runDir]=compareWireApertures(here,options);
    return
end
if isempty(options.Frames), options.Frames=50:300; end
cfg = options;
cfg.fileID = '112221';
cfg.inputFile = fullfile(cfg.DataFolder,[cfg.fileID 'PAUS.bin']);
cfg.reader = which('ReadFilePAUS');
cfg.referenceBeamformer = which('PA_SAFT');
cfg.beamformer = 'batchSAFT';
cfg.RFCenterLine = 0;
cfg.RFCenterSample = 0;
cfg.snrHelper = which('PA_snr_contrast');
assert(~isempty(cfg.reader),'Add the folder containing ReadFilePAUS.m to the MATLAB path.');
assert(strcmpi(cfg.referenceBeamformer,fullfile(here,'PA_SAFT.m')) && ...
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
cfg.methodNames = ["Original","SAFT","SAFT_CF","Ideal_SAFT","Ideal_SAFT_CF"];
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
if ~cfg.LegacyIdeal
    [results,runDir] = uncompensatedSweep(here,cfg,p);
    return
end

% Legacy ideal-delay workflow only.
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
edges = cfg.passband_Hz/(cfg.fs_Hz/2);
kernel = fir2(cfg.filterOrder,[0 edges(1) edges(1) edges(2) edges(2) 1],[0 0 1 1 0 0]);

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
runDir = fullfile(here,'wire_phantom_linear',sprintf('%s_%dframes_delay%g_cap%d', ...
    stamp,numel(cfg.Frames),cfg.DelayMultiplier,max(p.N_saft)-1));
[ok,msg,id] = mkdir(runDir);
assert(ok && isempty(id),'Cannot create a new run folder: %s',msg);
mkdir(fullfile(runDir,'frames'));
mkdir(fullfile(runDir,'reconstructions'));
mkdir(fullfile(runDir,'rf_delays'));
if cfg.SaveEnvelopes
    mkdir(fullfile(runDir,'envelopes'));
end
fprintf('Output folder: %s\n',runDir);
copyfile([mfilename('fullpath') '.m'],fullfile(runDir,'run_wirephantom_SAFT_linear.m.txt'));
save(fullfile(runDir,'settings.mat'),'cfg','p','kernel');
nFrames = numel(cfg.Frames);

nMethods = numel(cfg.methodNames);
metrics = cell(nFrames,nMethods);
profiles = cell(nFrames,nMethods);
peakTables = cell(nFrames,1);
delayTables = cell(nFrames,1);
rfViews = cell(nFrames,1);
centroidInfo.frameNumbers = cfg.Frames;
peakFields = {'raw','saft','saftcf','idealSaft','idealSaftcf'};
for m = 1:nMethods
    centroidInfo.(peakFields{m}) = zeros(nFrames,2);
end
for k = 1:nFrames
    frame = cfg.Frames(k);
    frameCfg = cfg;
    frameCfg.Frame = frame;
    fprintf('Frame %d (%d/%d) ... ',frame,k,nFrames);
    t = tic;
    acquisition = ReadFilePAUS(char(cfg.DataFolder),frame,cfg.fileID);
    rf = acquisition{1}(1:cfg.depthSamples,:).';
    clear acquisition
    rf(:,1:200) = 0;
    % Keep the existing RF compensation and scale of each PA_SAFT branch.
    % Skip PA_reconstruction and all post-log normalization for measurements.
    [original,saft,saftCF] = batchSAFT(rf,p,true);
    envelopes = {linearEnvelope(original,kernel),linearEnvelope(saft,kernel), ...
        linearEnvelope(saftCF,kernel)};
    clear original saft saftCF
    [rawLine,rawSample] = findPeak(envelopes{1},cfg.validDepth);
    offsets = (-cfg.roiHalfWidth:cfg.roiHalfWidth)';
    rows = mod(rawLine-1+offsets,cfg.lines)+1; % circular angular axis
    cols = intersect(rawSample+(-cfg.roiHalfDepth:cfg.roiHalfDepth),cfg.validDepth);
    % Define the same two background regions for every reconstruction.
    side = sideRegions(rawLine,rawSample,cfg);
    for m = 1:nMethods
        if m==4
            % Use the same single calibration and signed lookups as the single-frame run.
            rfView = apertureRF(rf,p,frameCfg,metrics{k,3}.PeakLine,metrics{k,3}.PeakSample);
            [ideal,idealCF,idealBeamforming] = beamformIdeal(rf,p,rfView,frameCfg);
            envelopes{4} = linearEnvelope(ideal,kernel);
            envelopes{5} = linearEnvelope(idealCF,kernel);
            clear ideal idealCF
        end
        [metrics{k,m},profiles{k,m}] = measureWire(envelopes{m},rows,cols, ...
            offsets,frame,cfg.methodNames(m),cfg,side);
        centroidInfo.(peakFields{m})(k,:) = [metrics{k,m}.PeakLine metrics{k,m}.PeakSample];
    end
    [peaks,rfView.rf69] = measurePositivePeaks69(rf,rfView,frameCfg);
    [peakTables{k},delayTables{k}] = annotateRF(peaks,rfView,frameCfg);
    rfViews{k} = rfView;
    clear rf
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
    for m = 1:nMethods
        padded = [envelopes{m}; envelopes{m}(1,:)];
        profiles{k,m}.detail = single(interp2(padded,depthQuery,angleQuery,'linear',0));
        profiles{k,m}.detailAxis_mm = detailAxis;
    end
    % One standalone file per frame, including signed input RF and dynamic lookups.
    % Keep the per-frame MAT readable without MATLAB table/string support.
    rfView.ideal = rmfield(rfView.ideal,'table');
    rfView.ideal.rule = char(rfView.ideal.rule);
    idealBeamforming.rule = char(idealBeamforming.rule);
    positivePeaks69 = table2struct(peakTables{k},'ToScalar',true);
    positivePeaks69.Rule = char(positivePeaks69.Rule(1));
    frameMetrics = [metrics{k,:}];
    for m = 1:nMethods, frameMetrics(m).Method = char(frameMetrics(m).Method); end
    frameProfiles = profiles(k,:);
    polarView = zeros(numel(viewLines),numel(viewDepths),nMethods,'single');
    for m = 1:nMethods
        polarView(:,:,m) = single(envelopes{m}(viewLines,viewDepths));
    end
    save(fullfile(runDir,'frames',sprintf('frame_%03d.mat',frame)), ...
        'frame','rfView','frameMetrics','frameProfiles','polarView','viewOffsets','viewDepths', ...
        'positivePeaks69','idealBeamforming','-v6');
    if cfg.RenderFrames
        plotFrame(envelopes,frameProfiles,struct2table(vertcat(metrics{k,:})), ...
            frameCfg,fullfile(runDir,'reconstructions'),[1 2 4 3 5]);
        plotApertureRF(rfViews{k},frameCfg,fullfile(runDir,'rf_delays'));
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
        clear envRaw envSAFT envSAFTCF envIdealSAFT envIdealSAFTCF
    end
    clear envelopes padded
    fprintf('depth %.3f mm, current / ideal SAFT-CF FWHM %.3f / %.3f mm (%.1f s)\n', ...
        metrics{k,3}.Depth_mm,metrics{k,3}.FWHM_mm,metrics{k,5}.FWHM_mm,toc(t));
end

% Each row of the wide table represents one acquisition, including the focus.
measurements = struct2table(vertcat(metrics{:}));
n = nFrames;
depths = reshape(measurements.Depth_mm,n,nMethods);
depth = mean(depths(:,1:3),2); % retain the old three-method mean for legacy plots
lambda = cfg.soundSpeed_m_s*1000/cfg.centerFrequency_Hz;
NA = (cfg.diameter_mm/2)./hypot(cfg.diameter_mm/2,depth);
theory = lambda./(0.9*NA);
comparison = table(cfg.Frames(:),depth,theory,'VariableNames', ...
    {'Frame','MeanDepth_mm','TheoryFWHM_mm'});
for m = 1:nMethods
    ii = (m-1)*n+(1:n);
    prefix = cfg.methodNames(m) + "_";
    comparison.(prefix+"FWHM_mm") = measurements.FWHM_mm(ii);
    comparison.(prefix+"FWHM_lines") = measurements.FWHM_lines(ii);
    comparison.(prefix+"BelowTwoIntervals") = measurements.BelowTwoIntervals(ii);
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
comparison.N_saft = cellfun(@(v) v.N_saft,rfViews);
comparison.TotalLines = 2*comparison.N_saft-1;
for m = 2:3
    current = cfg.methodNames(m)+"_";
    trial = cfg.methodNames(m+2)+"_";
    comparison.(trial+"WidthReduction_pct") = 100*(1-comparison.(trial+"FWHM_mm")./comparison.(current+"FWHM_mm"));
    comparison.(trial+"SNRgain2D_dB") = comparison.(trial+"SNR2D_dB")-comparison.(current+"SNR2D_dB");
    comparison.(trial+"ContrastGain2D_dB") = comparison.(trial+"Contrast2D_dB")-comparison.(current+"Contrast2D_dB");
end
positivePeaks69 = vertcat(peakTables{:});
idealDelays = vertcat(delayTables{:});
depthData = collectDepthData(positivePeaks69,idealDelays,comparison,cfg);
writetable(positivePeaks69,fullfile(runDir,'positive_peaks_69.csv'));
writetable(idealDelays,fullfile(runDir,'ideal_delays.csv'));
writetable(sortrows(comparison,{'SAFT_CF_Depth_mm','Frame'}),fullfile(runDir,'comparison_by_depth.csv'));
save(fullfile(runDir,'depth_data.mat'),'depthData','positivePeaks69','idealDelays','comparison','-v7');
measurements = sortrows(measurements,{'Frame','Method'});
% Compact run summary for comparing delays and aperture settings.
summary = table(cfg.methodNames(:),'VariableNames',{'Method'});
summary.DelayMultiplier = repmat(cfg.DelayMultiplier,nMethods,1);
summary.MaxUsedNeighborsPerSide = repmat(max(p.N_saft)-1,nMethods,1);
for m = 1:nMethods
    subset = measurements(measurements.Method==cfg.methodNames(m),:);
    summary.Frames(m) = height(subset);
    summary.MedianFWHM_mm(m) = median(subset.FWHM_mm);
    summary.MedianSNR_dB(m) = median(subset.SNR_dB);
    summary.MedianContrast_dB(m) = median(subset.Contrast_dB);
    summary.MedianSNR2D_dB(m) = median(subset.SNR2D_dB);
    summary.MedianContrast2D_dB(m) = median(subset.Contrast2D_dB);
    summary.MedianSNRChange_dB(m) = median(subset.SNR2D_dB-subset.SNR_dB);
    summary.MedianContrastChange_dB(m) = median(subset.Contrast2D_dB-subset.Contrast_dB);
    summary.BelowTwoIntervals(m) = nnz(subset.BelowTwoIntervals);
    summary.MinFitR2(m) = min(subset.FitR2);
    summary.OutsideROICount(m) = nnz(subset.GlobalOutsideROI);
end
coordinates = measurements(:,{'Frame','Method','PeakLine','PeakSample','Depth_mm','Radius_mm', ...
    'Angle_deg','X_mm','Y_mm','GlobalOutsideROI','PeakAtROIEdge'});
byDepth = sortrows(measurements(:,{'Frame','Method','Depth_mm','FWHM_mm','SNR2D_dB', ...
    'Contrast2D_dB','FitR2','FitConverged','BelowTwoIntervals','Background2DClipped'}),{'Depth_mm','Method'});
writetable(coordinates,fullfile(runDir,'target_coordinates.csv'));
writetable(byDepth,fullfile(runDir,'metrics_by_depth.csv'));
disp(summary);
writetable(summary,fullfile(runDir,'summary.csv'));
results = struct('settings',cfg,'summary',summary,'comparison',comparison,'measurements',measurements, ...
    'centroidInfo',centroidInfo,'profiles',{profiles},'rfViews',{rfViews}, ...
    'coordinates',coordinates,'byDepth',byDepth,'depthData',depthData, ...
    'positivePeaks69',positivePeaks69,'idealDelays',idealDelays);
save(fullfile(runDir,'results.mat'),'results','-v7');
save(fullfile(runDir,'centroidInfo.mat'),'centroidInfo');
writetable(comparison,fullfile(runDir,'comparison.csv'));
writetable(measurements,fullfile(runDir,'measurements.csv'));
plotDepthMaps(depthData,cfg,runDir);
plotIdealPerformance(comparison,cfg,runDir);
plotBackgroundComparison(comparison,cfg,runDir);
plotBackgroundRegions(profiles,comparison,cfg,runDir);
plotPerformance(comparison,cfg,runDir);
if nFrames<=25, plotProfiles(profiles,comparison,cfg,runDir); end
plotReconstructions(profiles,comparison,cfg,runDir);
fprintf('Finished %d frames. Saved results in %s\n',nFrames,runDir);
end

function [peaks,delays] = annotateRF(peaks,v,cfg)
% Attach one common reference depth to each row. Keep exact peak depth
% separately. Compute extra signed picks for diagnosis only, outside N_saft.
id = table(cfg.Frame,v.centerLine,v.centerSample,v.centerSample*cfg.dz_mm, ...
    'VariableNames',{'Frame','CenterLine','CenterSample','ReferenceDepth_mm'});
delays = [repmat(id,height(v.ideal.table),1) v.ideal.table];
peaks = [repmat(id,height(peaks),1) peaks(:,2:end)];
if v.ideal.rule=="minimum"
    [value,k] = min(v.rf69,[],2);
else
    [value,k] = max(v.rf69,[],2);
end
peaks.Rule = repmat(v.ideal.rule,height(peaks),1);
peaks.ExtremumSample = reshape(v.samples(k),[],1);
peaks.SignedRF = value;
peaks.ReferenceSample = repmat(v.ideal.referenceSample,height(peaks),1);
peaks.IdealShift_samples = peaks.ExtremumSample-v.ideal.referenceSample;
peaks.IdealShift_ns = peaks.IdealShift_samples*(1e9/cfg.fs_Hz);
peaks.ExtremumTieCount = sum(v.rf69==value,2);
peaks.ExtremumAtADCLimit = value<=-1 | value>=1-1/32768;
peaks.ExtremumAtWindowEdge = k==1 | k==numel(v.samples);
inside = peaks.InAperture;
idx = v.N_saft+peaks.Offset(inside);
assert(isequal(peaks.IdealShift_samples(inside),v.ideal.shiftSamples(idx)), ...
    'Frame %d. Delay picks differ from the calibrated aperture.',cfg.Frame);
end

function d = collectDepthData(peaks,delays,T,cfg)
% Keep acquisition order and every frame, even where depths repeat.
d.frame = T.Frame;
d.depth_mm = T.SAFT_CF_Depth_mm;
d.centerLine = peaks.CenterLine(35:69:end);
d.centerSample = peaks.CenterSample(35:69:end);
d.offsets = -34:34;
d.N_saft = T.N_saft;
d.rule = peaks.Rule(35:69:end);
d.maxPositiveRF = reshape(peaks.MaxPositiveRF,69,[]).';
d.peakSample = reshape(peaks.PeakSample,69,[]).';
d.inAperture = reshape(peaks.InAperture,69,[]).';
d.idealShift69_samples = reshape(peaks.IdealShift_samples,69,[]).';
d.idealShift69_ns = d.idealShift69_samples*(1e9/cfg.fs_Hz);
% Only active offsets are used at the reference depth. Missing shifts are
% NaN so the true zero delays (notably near focus) remain distinct.
d.idealShift_samples = nan(height(T),69);
d.currentShift_samples = nan(height(T),69);
[found,row] = ismember(delays.Frame,T.Frame);
inside = abs(delays.Offset)<=34;
assert(all(found) && all(peaks.Frame(35:69:end)==d.frame));
I = sub2ind(size(d.idealShift_samples),row(inside),35+delays.Offset(inside));
d.idealShift_samples(I) = delays.IdealShift_samples(inside);
d.currentShift_samples(I) = delays.SAFTShift_samples(inside);
d.idealShift_ns = d.idealShift_samples*(1e9/cfg.fs_Hz);
d.currentShift_ns = d.currentShift_samples*(1e9/cfg.fs_Hz);
assert(isequal(isfinite(d.idealShift_samples),d.inAperture) && ...
    all(d.idealShift_samples(:,35)==0) && all(d.centerSample*cfg.dz_mm==d.depth_mm));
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
% Follow PA_wirephantom_SAFT_demo: theta = atan2(x,y), radius from rotation center.
theta = line*cfg.dTheta-pi;
r.Angle_deg = theta*180/pi;
r.X_mm = radius*sin(theta);
r.Y_mm = radius*cos(theta);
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
names = ["Original","SAFT","SAFT-CF"];
metrics = ["SNR","Contrast"];
for j = 1:2
    fields = cfg.methodNames(1:3)+"_"+metrics(j);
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
title(layout,sprintf('Wire phantom  |  Fixed 2D background  |  %d frames  |  delay multiplier %g',height(T),cfg.DelayMultiplier));
ylabelText = {'Lateral FWHM (mm)','SNR (dB)','Contrast (dB)'};
fields = ["FWHM_mm","SNR2D_dB","Contrast2D_dB"];
for j = 1:3
    ax = nexttile(layout);
    hold(ax,'on');
    plot(ax,depth,T.("Original_"+fields(j)),'-o','LineWidth',1.65, ...
        'Color',[0.10 0.32 0.65],'MarkerSize',3,'DisplayName','Original');
    plot(ax,depth,T.("SAFT_"+fields(j)),'-^','LineWidth',1.0, ...
        'Color',[0.43 0.34 0.65],'MarkerSize',3,'DisplayName','Plain SAFT');
    plot(ax,depth,T.("SAFT_CF_"+fields(j)),'-s','LineWidth',1.15, ...
        'Color',[0.82 0.28 0.08],'MarkerSize',3,'DisplayName','SAFT (CF)');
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
title(layout,'Wire profiles and Gaussian fits  |  Original (blue) and SAFT-CF (orange)');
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
fig = figure('Color','w','Position',[20 20 1620 960],'Name','Wire image comparison');
layout = tiledlayout(fig,numel(examples),5,'TileSpacing','compact','Padding','compact');
title(layout,sprintf('Wire-centered Cartesian views  |  %g dB display',cfg.displayRange_dB));
labels = ["Original","SAFT","SAFT-CF","Ideal SAFT","Ideal SAFT-CF"];
for k = examples
    for m = [1 2 4 3 5]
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

function [raw,saft,weighted,summed] = batchSAFT(raw,p,legacyScaling)
% Equivalent to PA_SAFT, vectorized over lines at each active offset.
% Visit neighbors in ascending source-line order, including the circular seam.
saft = raw;
energy = abs(raw).^2;
lines = size(raw,1);
m = double(max(p.N_saft))-1;
z = (p.Nsz+1:p.Nez)';
for pass = 1:4
    if pass==1 || pass==3, offsets = 1:m; else, offsets = -m:-1; end
    for d = offsets
        mask = p.N_saft(:)>abs(d);
        cols = z(mask);
        src = round(cols+p.time_delay(mask,abs(d)));
        switch pass
            case 1, target = lines-d+1:lines;  % wrapped, low source index
            case 2, target = 1-d:lines;
            case 3, target = 1:lines-d;
            case 4, target = 1:-d;             % wrapped, high source index
        end
        a = raw(mod(target-1+d,lines)+1,src);
        saft(target,cols) = saft(target,cols)+a;
        energy(target,cols) = energy(target,cols)+abs(a).^2;
    end
end
outside = [1:p.Nsz p.Nez:size(raw,2)];
if nargout>3
    summed = saft;  % before division by the number of contributing lines
    summed(:,outside) = 0;
end
nf = 2*double(p.N_saft(:)).'-1;
cf = abs(saft(:,z)).^2./(energy(:,z).*nf);
cf(isnan(cf)) = 0;
saft(:,z) = saft(:,z)./nf;
weighted = raw;
weighted(:,z) = saft(:,z).*cf;
if legacyScaling
    % Reproduce historical measurements only in LegacyIdeal mode.
    scale = reshape(p.amp_norm,1,[]);
    raw(:,z) = raw(:,z)./scale;
    saft(:,z) = saft(:,z)./scale;
    weighted(:,z) = weighted(:,z)./scale;
    raw = raw/max(abs(raw(:)));
    saft = saft/max(abs(saft(:)));
    weighted = weighted/max(abs(weighted(:)));
end
raw(:,outside) = 0;
saft(:,outside) = 0;
weighted(:,outside) = 0;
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

function plotFrame(env,profiles,T,cfg,runDir,order)
side = profiles{1}.background2D;
span = min(cfg.lines/2-1,cfg.BackgroundOffsets(2)+10);
offsets = -span:span;
lines = mod(side.referenceLine-1+offsets,cfg.lines)+1;
halfDepth = max(120,cfg.BackgroundHalfDepth+8);
cols = intersect(side.referenceSample+(-halfDepth:halfDepth),cfg.validDepth);
names = ["Original","Current SAFT","Current SAFT-CF","Ideal SAFT","Ideal SAFT-CF"];
n = numel(order);
caption = 'Current and ideal delays  |  Same wire and background regions';
file = sprintf('frame_%03d.png',cfg.Frame);
fig = figure('Name',caption,'Color','w','Visible','off','Position',[30 45 410*n+90 940]);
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
close(fig);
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
end

function plotApertureRF(v,cfg,runDir)
% A common gain and vertical baselines make the three views comparable.
count = numel(v.lines);
mid = v.N_saft;
a = v.ideal;
fig = figure('Name','SAFT input RF','Visible','off','Color','w','Position',[20 40 1740 max(695,25*(count+4)+290)]);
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
close(fig);
end

function plotDepthMaps(d,cfg,runDir)
% Measured depths are unevenly spaced and sometimes repeat. Use midpoints
% of adjacent distinct depths as cell boundaries. Average repeats only for
% the displayed cells, never for the raw tables or quantitative analysis.
[z,first,group] = unique(d.depth_mm);
if numel(z)>1
    delta = diff(z)/2;
    edges = [z(1)-delta(1); z(1:end-1)+delta; z(end)+delta(end)];
else
    edges = z+[-1;1]*cfg.dz_mm/2;
end
x = d.offsets;
% New comparison stores [conventional, geometric, Peak50] in columns.
N = d.N_saft(first,end)-0.5;
fig = figure('Name','Positive RF peaks','Color','w','Position',[100 90 1060 820]);
ax = axes(fig);
depthCells(ax,x,edges,group,d.maxPositiveRF);
colormap(ax,parula(256));
clim(ax,[0 1]);
cb = colorbar(ax); cb.Label.String = 'Positive RF maximum (fraction of ADC full scale)';
hold(ax,'on');
plot(ax,[-N N],z,'w--','LineWidth',1.25);
if cfg.focalDepth_mm>edges(1) && cfg.focalDepth_mm<edges(end)
    yline(ax,cfg.focalDepth_mm,':','15 mm focus','LineWidth',1.3,'Color','w', ...
        'LabelHorizontalAlignment','left','LabelVerticalAlignment','bottom');
end
title(ax,{sprintf('Positive peaks of the undelayed RF   |   %d frames, %d depths',numel(d.frame),numel(z)),...
    'Dashed boundaries show the active aperture. Repeated depths are averaged for display.'});
if cfg.LegacyIdeal
    xlabel(ax,'A-line offset from the current SAFT-CF peak');
else
    xlabel(ax,'A-line offset from the conventional peak (white boundaries show Peak50)');
end
ylabel(ax,'Acoustic depth from probe surface (mm)');
exportgraphics(fig,fullfile(runDir,'positive_peaks_69_by_depth.png'),'Resolution',170);
if ~cfg.LegacyIdeal, return; end

fig = figure('Name','Current and ideal RF delays','Color','w','Position',[40 80 1360 780]);
layout = tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');
title(layout,{'RF delays in the active aperture   |   Positive shifts read later samples', ...
    'Blank cells are outside the aperture. Repeated depths are averaged for display.'});
data = {d.currentShift_ns,d.idealShift_ns};
names = {'Current SAFT','Ideal from signed RF extrema'};
shifts = [abs(d.currentShift_ns(:));abs(d.idealShift_ns(:));1];
bound = max(shifts(isfinite(shifts)));
mask = abs(x)<max(d.N_saft);
colormap(fig,interp1([0 .5 1],[.04 .24 .57;.995 .98 .92;.73 .10 .04],linspace(0,1,257)));
for j = 1:2
    ax = nexttile(layout);
    depthCells(ax,x(mask),edges,group,data{j}(:,mask));
    clim(ax,[-bound bound]);
    ax.Color = [.90 .92 .94];
    if cfg.focalDepth_mm>edges(1) && cfg.focalDepth_mm<edges(end)
        yline(ax,cfg.focalDepth_mm,'k:','15 mm','LabelHorizontalAlignment','left');
    end
    title(ax,names{j});
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'RF lookup shift (ns)';
xlabel(layout,'A-line offset from the current SAFT-CF peak');
ylabel(layout,'Acoustic depth from probe surface (mm)');
exportgraphics(fig,fullfile(runDir,'ideal_delays_by_depth.png'),'Resolution',170);
end

function depthCells(ax,x,edges,group,data)
% Explicit cell edges avoid imagesc's evenly spaced vertical axis.
C = nan(numel(edges)-1,numel(x));
for i = 1:size(C,1)
    C(i,:) = mean(data(group==i,:),1,'omitnan');
end
C = C([1:end end],[1:end end]);
alpha = double(isfinite(C));
C(~isfinite(C)) = 0;
surface(ax,[x-0.5 x(end)+0.5],edges,zeros(size(C)),C,'FaceColor','flat', ...
    'EdgeColor','none','FaceAlpha','flat','AlphaData',alpha,'AlphaDataMapping','none');
view(ax,2);
set(ax,'YDir','reverse','Layer','top','FontSize',12,'Box','on');
xlim(ax,[x(1)-0.5 x(end)+0.5]); ylim(ax,edges([1 end]));
if numel(x)==69, xticks(ax,[-34 -30:5:30 34]); end
end

function plotIdealPerformance(T,cfg,runDir)
% Every fit appears at the same pre-calibration reference depth across
% methods. Dots are individual frames. Lines are 0.25 mm bin medians.
depth = T.SAFT_CF_Depth_mm;
[~,~,bin] = unique(floor(depth/0.25));
mid = accumarray(bin,depth,[],@median);
fig = figure('Name','Current versus ideal delays','Color','w','Position',[40 40 1380 990]);
layout = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
title(layout,{sprintf('Wire phantom   |   %d frames   |   Matched 2D background regions',height(T)),...
    'Points show individual frames. Lines show medians in 0.25 mm depth bins. Open circles mark fits below two A-line intervals.'});
names = ["SAFT","SAFT-CF"];
methods = ["SAFT","Ideal_SAFT"; "SAFT_CF","Ideal_SAFT_CF"];
fields = ["FWHM_mm","SNR2D_dB","Contrast2D_dB"];
labels = ["Lateral FWHM (mm)","SNR (dB)","Contrast (dB)"];
colors = [.035 .32 .63;.86 .28 .035];
for j = 1:3
    Y = T{:,cellstr(reshape(methods,1,[])+"_"+fields(j))};
    extent = [min(Y(:)) max(Y(:))];
    padding = max(diff(extent)*0.06,0.025);
    for m = 1:2
        ax = nexttile(layout); hold(ax,'on');
        lines = gobjects(2,1);
        for a = 1:2
            prefix = methods(m,a)+"_";
            y = T.(prefix+fields(j));
            narrow = T.(prefix+"BelowTwoIntervals") & (j==1);
            tone = colors(a,:);
            plot(ax,depth(~narrow),y(~narrow),'.','MarkerSize',8,'Color',tone*.74+.26);
            plot(ax,depth(narrow),y(narrow),'o','MarkerSize',4,'Color',tone);
            med = accumarray(bin,y,[],@median);
            lines(a) = plot(ax,mid,med,'-','LineWidth',1.9,'Color',tone);
        end
        if cfg.focalDepth_mm>=min(depth) && cfg.focalDepth_mm<=max(depth)
            xline(ax,cfg.focalDepth_mm,':','15 mm','Color',[.32 .35 .38],'LabelOrientation','horizontal');
        end
        xlim(ax,[min(depth)-.18 max(depth)+.18]);
        ylim(ax,extent+[-padding padding]);
        ylabel(ax,labels(j));
        ax.FontSize = 11; grid(ax,'on'); ax.GridAlpha = .13;
        if j==1, title(ax,names(m)); end
        if j==1 && m==1
            lg = legend(ax,lines,{'Current delays','Ideal delays'},'Orientation','horizontal','Box','off');
            lg.Layout.Tile = 'north';
        end
    end
end
xlabel(layout,'Acoustic depth of the current SAFT-CF peak (mm)');
exportgraphics(fig,fullfile(runDir,'performance_ideal.png'),'Resolution',170);
end

function [results,out]=compareWireApertures(here,opt)
% Compare the transferred tables exactly as used for PA elastography.
% A replay uses the saved measurements, without touching the raw file.
if strlength(opt.ComparisonRun)>0
    out=char(opt.ComparisonRun);
    S=load(fullfile(out,'comparison_settings.mat'),'B'); B=S.B;
    S=load(fullfile(out,'frame_screen.mat'),'Q'); Q=S.Q;
    if isfile(fullfile(out,'measurements.csv'))
        M=readtable(fullfile(out,'measurements.csv'),'TextType','string');
        bool={'CF','CenterClipped','FullBackground','FullROI','BelowTwoIntervals','FitOK'};
        for j=1:numel(bool), M.(bool{j})=logical(M.(bool{j})); end
        check=wireControlCheck(M,B.archive);
    else
        S=load(fullfile(out,'selected_frames.mat'),'frames');
        [M,check]=evaluateWireSweep(B,Q,S.frames,out);
    end
else
    frames=opt.Frames;
    if isempty(frames), frames=1:370; end
    assert(max(frames)<=370 && numel(unique(frames))==numel(frames), ...
        'Select unique frames in 1:370 for the single-wire acquisition.');
    assert(opt.DelayMultiplier==1.5 && opt.MaxNeighborsPerSide==250 && ...
        isequal(opt.BackgroundOffsets,[60 90]) && opt.BackgroundHalfDepth==36, ...
        'Aperture comparisons require the original calibration settings.');
    stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
    out=fullfile(here,'wire_phantom_linear',['aperture_comparison_' stamp]);
    [ok,msg,id]=mkdir(out);
    assert(ok && isempty(id),'Cannot create a new run folder. %s',msg);
    copyfile(fullfile(here,'run_wirephantom_SAFT_linear.m'), ...
        fullfile(out,'run_wirephantom_SAFT_linear.m.txt'));
    save(fullfile(out,'selected_frames.mat'),'frames');
    rawFile=fullfile(opt.DataFolder,'112221PAUS.bin');
    B=prepareWireComparison(here,rawFile,out,opt.ValidateApertures);
    Q=screenWire(B,out);
    [M,check]=evaluateWireSweep(B,Q,frames,out);
end
assert(height(unique(M(:,{'Frame','Method','CF'})))==height(M),'Duplicate method results.');
assert(all(check.ChangedPeaks==0 & check.MaxWidthError_mm<1e-4 & ...
    check.MaxSNRError_dB<1e-6 & check.MaxContrastError_dB<1e-6), ...
    'Baseline agreement failed. Inspect control_check.csv.');
[T,P]=wireComparisons(M,B.names);
writetable(T,fullfile(out,'summary.csv'));
writetable(P,fullfile(out,'paired.csv'));
writetable(T(T.Region=="All" & (T.Group=="Complete" | ...
    (T.Group=="Reference" & startsWith(T.Method,"CV_"))),:),fullfile(out,'overall.csv'));
results=struct('measurements',M,'summary',T,'paired',P,'screen',Q,'control',check, ...
    'methods',B.names,'cfg',B.cfg,'runDir',out);
save(fullfile(out,'comparison.mat'),'results','-v7');
plotWireApertures(M,B,out);
plotWireExamples(M,B,out);
plotWireValidation(P,out);
plotWireSampling(M,Q,B,out);
disp(T(T.Group=="Complete" & T.Region=="All",:));
fprintf('Comparison of %d in-gate frames saved to %s\n',numel(unique(M.Frame)),out);
end

function B = prepareWireComparison(here,rawFile,out,doCV)
% The all-depth presets used by PAelastography_SAFT_demo are frozen controls.
% Calibrate a second copy using only the other depths for each outer fold.
base=fullfile(here,'wire_phantom_linear');
ref=fullfile(base,'20261223_183549_301_251frames_delay1.5_cap18');
smooth=fullfile(base,'smoothed_20261224_130927_666_251frames');
cal=fullfile(here,'elastography','aperture_comparison','calibration_251');
A=load(fullfile(ref,'depth_data.mat'),'depthData','positivePeaks69');
d=A.depthData;
S=load(fullfile(smooth,'delay_data.mat'),'pCurrent','pSmooth','cfg','kernel','frameNumbers','centerSample');
cfg=S.cfg;
cfg.inputFile=string(rawFile);
info=dir(rawFile);
assert(isscalar(info) && info.bytes==cfg.inputBytes && info.bytes==370*8192*1000*2, ...
    'Expected the original 370-frame 112221PAUS.bin recording.');
assert(isequal(d.frame(:),(50:300)') && isequal(d.frame(:),S.frameNumbers(:)) && ...
    isequal(d.centerSample(:),S.centerSample(:)) && isequal(d.offsets,-34:34));
P0=load(fullfile(here,'SAFT_param.mat'),'SAFT_param');
current=P0.SAFT_param;
current.time_delay=current.time_delay*1.5;
matched=current;
expanded=matched.N_saft(:)==1;
matched.time_delay(expanded,1)=0;
matched.N_saft(expanded)=2;
assert(isequaln(matched,S.pCurrent),'Saved wire baseline has changed.');
names=["Current" "Matched" "Smoothed" "RefitOnly" "Peak50" "Peak25" "Energy95" "Stable" "Split"];
P={current,matched,S.pSmooth};
for m=4:numel(names)
    t=load(fullfile(cal,names(m)+".mat"),'SAFT_param','method','train','opt');
    assert(t.method==names(m) && t.opt.RefitAll && all(t.train) && numel(t.train)==251);
    P{m}=t.SAFT_param;
end
opt=t.opt;
% Interleaved folds in depth, never in frame order (which alternates directions).
[~,~,g]=unique(d.centerSample(:));
fold=1+mod(g-1,5);
parts=cell(5,1); validation=table;
if doCV
    for k=1:5
        use=fold~=k;
        assert(isempty(intersect(d.centerSample(use),d.centerSample(~use))));
        [parts{k},~,score]=fitApertureTables(d,A.positivePeaks69,matched,cfg,opt,use);
        score.Fold=repmat(k,height(score),1);
        validation=[validation;score]; %#ok<AGROW>
        fprintf('Fold %d/5, excluded %d frames at %d unique depths.\n',k,nnz(~use),numel(unique(d.centerSample(~use))));
    end
    writetable(validation,fullfile(out,'delay_validation.csv'));
    writetable(table(d.frame(:),d.depth_mm(:),d.centerSample(:),fold,'VariableNames', ...
        {'Frame','ReferenceDepth_mm','Sample','TestFold'}),fullfile(out,'folds.csv'));
end
O=readtable(fullfile(ref,'measurements.csv'),'TextType','string');
SM=readtable(fullfile(smooth,'measurements.csv'),'TextType','string');
orig=sortrows(O(O.Method=="Original",:),'Frame');
assert(isequal(orig.Frame,d.frame(:)));
pc=A.positivePeaks69;
clip=pc.ExtremumAtADCLimit(35:69:end) | pc.AtADCLimit(35:69:end);
B=struct('cfg',cfg,'kernel',S.kernel,'names',names,'tables',{P},'folds',{parts}, ...
    'fold',fold,'frame',d.frame(:),'peakSample',orig.PeakSample,'peakLine',orig.PeakLine, ...
    'referenceSample',d.centerSample(:),'clip',clip,'doCV',doCV,'validation',validation, ...
    'archive',SM,'reference',O,'calibrationDir',cal);
save(fullfile(out,'comparison_settings.mat'),'B','-v7');
end

function [models,D,cv]=fitApertureTables(d,peaks,p,cfg,opt,train)
% Never use peakSample for timing. It is the positive maximum even on the
% prefocal side where the timing criterion is the RF minimum.
z=d.depth_mm(:); f=cfg.focalDepth_mm; grid=(p.Nsz+1:p.Nez)'*cfg.dz_mm;
L=34:-1:1; R=36:69;
assert(isequal(reshape(peaks.Frame,69,[]).',repmat(d.frame(:),1,69)) && ...
       isequal(reshape(peaks.Offset,69,[]).',repmat(-34:34,numel(z),1)));
asMap=@(x) reshape(x,69,[]).';
clipped=asMap(peaks.ExtremumAtADCLimit);
edge=asMap(peaks.ExtremumAtWindowEdge);
weakPeak=asMap(peaks.AtWindowEdge);
centralClip=clipped(:,35) | asMapCenter(peaks.AtADCLimit);
% A positive peak is a signal-strength proxy. Estimate its floor per frame
% from the outer 14 A-lines and fold the two halves before thresholding.
raw=double(d.maxPositiveRF);
floorRF=median(raw(:,abs(d.offsets)>=28),2);
amp=max(raw-floorRF,0);
amp(weakPeak)=0;
pairs=(amp(:,L)+amp(:,R))/2;
A=[amp(:,35) pairs];
A=A./max(max(A,[],2),eps);
% Use both sides for timing. Reduce influence of clipping without removing
% almost the entire focal band. Reject inconsistent lobes and window edges.
I=double(d.idealShift69_samples);
Y=(I(:,L)+I(:,R))/2;
ok=isfinite(Y) & min(raw(:,L),raw(:,R))>=2*floorRF & ...
    A(:,2:end)>=opt.MinPeak & abs(I(:,L)-I(:,R))<=10 & ...
    ~edge(:,L) & ~edge(:,R) & ~edge(:,35) & train;
sgn=2*double(z>f)-1;
ok=ok & sgn.*Y>=-1;
wt=max(0.1,A(:,2:end)).^0.5;
flag=clipped(:,L) | clipped(:,R) | clipped(:,35);
wt(flag)=wt(flag)*0.25;
% Collapse repeated physical depths. Training and validation never split
% frames having the same center sample.
[zz,~,group]=unique(z(train));
b=nan(numel(zz),35);
for k=1:35, b(:,k)=accumarray(group,A(train,k),[],@median); end
v=nan(numel(zz),34); w=v;
for k=1:34
    rows=ok(:,k);
    if ~any(rows), continue; end
    [~,gi]=ismember(z(rows),zz);
    v(:,k)=accumarray(gi,Y(rows,k),[numel(zz) 1],@median,NaN);
    w(:,k)=accumarray(gi,wt(rows,k),[numel(zz) 1],@mean,NaN);
end
% Leave each distinct training depth out. Select a smoothing half-width
% separately for each side of focus. Fit each |offset| independently.
widths=opt.HalfWidths_mm; nw=numel(widths);
pred=nan([size(v),nw]); fitted=nan(size(v)); reliable=false(size(v));
cv=table; Kgrid=zeros(numel(grid),4); law=nan(numel(grid),34);
inRange=false(size(grid)); gate=false(size(law)); gridAmp=nan(numel(grid),35);
for side=1:2
    on=(zz>f)==(side==2); g=(grid>f)==(side==2);
    x=zz(on);
    ig=find(g & grid>=x(1)-0.4 & grid<=x(end)+0.4);
    q=grid(ig);
    inRange(ig)=true;
    % Stabilize reliability fractions near the ends of the depth sweep.
    distance=abs(q-x');
    sorted=sort(distance,2);
    near=distance<=max(0.45,sorted(:,10));
    for k=1:34
        ids=find(on & isfinite(v(:,k)));
        if numel(ids)<5, continue; end
        for a=1:numel(ids)
            j=ids(a); other=ids(ids~=j);
            for h=1:nw
                pred(j,k,h)=localFit(zz(other),v(other,k),w(other,k),zz(j),widths(h));
            end
        end
    end
    e=reshape(abs(pred(on,:,:)-v(on,:)),[],nw);
    mae=mean(e,1,'omitnan');
    assert(all(isfinite(mae)),'Insufficient RF timing observations.');
    [~,best]=min(mae);
    labels=["Prefocal","Postfocal"];
    cv=[cv;table(repmat(labels(side),nw,1),widths(:),mae(:),mae(:)*1e9/cfg.fs_Hz, ...
        sum(isfinite(e),1)',(1:nw)'==best,'VariableNames', ...
        {'Region','HalfWidth_mm','MAE_samples','MAE_ns','HeldOutPairs','Selected'})]; %#ok<AGROW>
    for k=1:34
        ids=find(on & isfinite(v(:,k)));
        if numel(ids)<5, continue; end
        xx=zz(ids);
        for j=ids'
            fitted(j,k)=localFit(xx,v(ids,k),w(ids,k),zz(j),widths(best));
        end
        % Enforce data support before expanding the aperture. A missing
        % pair terminates the contiguous aperture, even if farther peaks exist.
        delta=abs(q-xx');
        support=min(delta,[],2)<=0.40 & sum(delta<=0.65,2)>=3;
        law(ig(support),k)=interp1(xx,fitted(ids,k),clamp(q(support),xx),'linear');
        err=abs(pred(ids,k,best)-v(ids,k));
        reliable(ids,k)=err<=opt.StableError_samples;
        gate(ig,k)=sum(near & reliable(on,k)',2)>=opt.StableFraction*sum(near,2);
    end
    % Smooth amplitude profiles in physical depth. Preserve off-axis lobes
    % by finding the outermost crossing instead of stopping at a central dip.
    B=b(on,:);
    for j=1:numel(q)
        dist=abs(x-q(j)); [~,order]=sort(dist);
        local=order(1:max(5,nnz(dist<=0.25)));
        a=median(B(local,:),1);
        a=a/max(max(a),eps); gridAmp(ig(j),:)=a;
        Kgrid(ig(j),1)=max([1 find(a(2:end)>=opt.PeakFractions(1),1,'last')]);
        Kgrid(ig(j),2)=max([1 find(a(2:end)>=opt.PeakFractions(2),1,'last')]);
        energy=[a(1)^2 2*a(2:end).^2];
        Kgrid(ig(j),3)=max(1,find(cumsum(energy)>=opt.EnergyFraction*sum(energy)-eps,1)-1);
        Kgrid(ig(j),4)=max(1,sum(cumprod(gate(ig(j),:))));
    end
end
% Clip isolated reversals of the fitted shift as |offset| increases.
supportK=sum(cumprod(isfinite(law),2),2);
sg=2*double(grid>f)-1;
law=cummax(max(0,sg.*law),2).*sg;
law((1:34)>supportK)=NaN;
inRange=inRange & supportK>=1;
Kold=p.N_saft(:)-1;
Kgrid=min(Kgrid,min(opt.MaxNeighbors,supportK));
% Fifth rule based on the first sweep (50:10:300). Keep the original
% aperture in the focal band. Transition over 0.5 mm on either side.
split=Kgrid(:,1);
split(grid>f)=Kgrid(grid>f,2);
blend=min(1,max(0,max(14.19-grid,grid-15.79)/0.5));
Kgrid(:,5)=min(min(opt.MaxNeighbors,supportK),round(Kold+(split-Kold).*blend));
Kgrid(~inRange,:)=repmat(Kold(~inRange),1,size(Kgrid,2));
Kall=[Kold Kgrid];
models=cell(1,size(Kall,2));
for m=1:size(Kall,2)
    t=p; t.N_saft(:)=1+Kall(:,m);
    t.time_delay(:)=0;
    for k=1:34
        use=Kall(:,m)>=k;
        calibrated=use & supportK>=k;
        fallback=use & ~calibrated;
        assert(~any(fallback & Kold<k),'Expanded aperture must have measured shifts.');
        t.time_delay(calibrated,k)=law(calibrated,k);
        t.time_delay(fallback,k)=p.time_delay(fallback,k);
    end
    models{m}=t;
end
D=struct('gridDepth_mm',grid,'foldedAmplitude',gridAmp,'signedDelay_samples',law, ...
    'signedDelay_ns',law*1e9/cfg.fs_Hz,'supportK',supportK,'inRange',inRange, ...
    'originalK',Kold,'selectedK',Kgrid,'fitDepth_mm',zz,'pairedSamples',v, ...
    'fitSamples',fitted,'reliable',reliable,'centralClip',centralClip, ...
    'noiseFloor',floorRF,'accepted',ok,'cvPrediction_samples',pred);
end

function m=asMapCenter(x)
m=x(35:69:end);
end

function q=clamp(q,x)
q=min(x(end),max(x(1),q));
end

function value=localFit(x,y,quality,x0,h)
% Robust local linear regression with a median slope start and Tukey weights.
dist=abs(x-x0); ds=sort(dist);
h=max(h,1.2*ds(min(9,numel(x))));
use=dist<h; u=x(use)-x0; v=y(use);
base=quality(use).*(1-(u/h).^2).^2;
du=u-u'; dv=v-v'; keep=du>0;
slope=median(dv(keep)./du(keep)); value=median(v-slope*u);
for j=1:3
    r=v-value-slope*u;
    scale=max(0.5,1.4826*median(abs(r-median(r))));
    weights=base.*max(0,1-(r/(4.685*scale)).^2).^2;
    if sum(weights)<eps, break; end
    weights=weights/sum(weights);
    center=sum(weights.*u); ybar=sum(weights.*v);
    var=sum(weights.*(u-center).^2);
    if var<eps, break; end
    slope=sum(weights.*(u-center).*(v-ybar))/var;
    value=ybar-slope*center;
end
end

function Q = screenWire(B,out)
% Screen uncropped PA samples in the two scan-direction sectors defined by
% the archived wire path. Never substitute a global maximum at another angle.
c=B.cfg;
n=370;
fd=fopen(c.inputFile,'r','ieee-be');
assert(fd>=0,'Cannot read %s.',c.inputFile);
closer=onCleanup(@()fclose(fd));
U=nan(n,9);
Z=c.validDepth(:);
odd=mod(B.frame,2)==1;
centers=[round(median(B.peakLine(~odd))) round(median(B.peakLine(odd)))];
assert(all(abs(B.peakLine(:)-reshape(centers(1+mod(B.frame,2)),[],1))<48));
% Extend each direction from the nearest 15 reference points. A +/-95-sample
% search excludes unrelated echoes and the repeatable end-of-record pulse.
expected=nan(n,1); expected(B.frame)=B.peakSample;
for parity=0:1
    ids=find(mod(B.frame,2)==parity);
    for side=1:2
        if side==1, group=ids(1:15); q=1:min(B.frame)-1;
        else, group=ids(end-14:end); q=max(B.frame)+1:n; end
        q=q(mod(q,2)==parity);
        expected(q)=polyval(polyfit(B.frame(group),B.peakSample(group),1),q);
    end
end
profile=zeros(2730,n,'single');
for f=1:n
    lines=centers(1+mod(f,2))+(-48:48);
    assert(fseek(fd,2*8192*((f-1)*1000+lines(1)-1),'bof')==0);
    data=fread(fd,[8192 numel(lines)],'*uint16');
    assert(size(data,2)==numel(lines));
    rf=double(data(1:2730,:))/32768-1;
    rf(1:200,:)=0;
    % Ungated location for inclusion. Use the original FIR and linear envelope.
    E=abs(hilbert(conv2(rf,B.kernel(:),'same')));
    profile(:,f)=max(E,[],2);
    search=intersect(round(expected(f))+(-95:95),221:2590);
    [peak,i]=max(reshape(E(search,:),[],1));
    [j0,ix]=ind2sub([numel(search),numel(lines)],i);
    sample=search(j0);
    clip=any(abs(rf(max(1,sample-60):min(2730,sample+60),ix))>=1-1/32768);
    % Match raw peak detection from the original compensated, gated data.
    y=zeros(c.depthSamples,numel(lines));
    y(Z,:)=rf(Z,:)./B.tables{1}.amp_norm(1:numel(Z));
    V=abs(hilbert(conv2(y,B.kernel(:),'same')));
    [~,i]=max(reshape(V(Z,:).',[],1));
    [ii,j]=ind2sub([numel(lines),numel(Z)],i);
    U(f,:)=[f lines(ix) sample sample*c.dz_mm peak clip lines(ii) Z(j) Z(j)*c.dz_mm];
end
Q=array2table(U,'VariableNames',{'Frame','UngatedLine','UngatedSample','UngatedDepth_mm','Peak','Clipped', ...
    'Line','Sample','Depth_mm'});
Q.PredictedSample=expected;
Q.InGate=ismember(Q.UngatedSample,Z);
Q.InReference=ismember(Q.Frame,B.frame);
assert(all(Q.InGate(B.frame)),'Check the reference wire track.');
% Require the same local sector maximum as used in the saved analysis.
dif=(Q.Line(B.frame)~=B.peakLine | Q.Sample(B.frame)~=B.peakSample);
fprintf('Screened %d frames, %d inside, %d differences from saved ROI anchors.\n',n,nnz(Q.InGate),nnz(dif));
Q.Line(B.frame)=B.peakLine;
Q.Sample(B.frame)=B.peakSample;
Q.Depth_mm=Q.Sample*c.dz_mm;
Q.ReferenceSample=Q.Sample;
Q.ReferenceSample(B.frame)=B.referenceSample;
Q.ReferenceDepth_mm=Q.ReferenceSample*c.dz_mm;
Q.CenterClipped=logical(Q.Clipped);
Q.CenterClipped(B.frame)=B.clip;
Q.FullBackground=Q.InGate & Q.Sample>=Z(1)+c.BackgroundHalfDepth & Q.Sample<=Z(end)-c.BackgroundHalfDepth;
Q.FullROI=Q.InGate & Q.Sample>=Z(1)+c.roiHalfDepth & Q.Sample<=Z(end)-c.roiHalfDepth;
Q.Cohort=repmat("OutOfGate",n,1);
Q.Cohort(Q.InGate)="Edge";
Q.Cohort(Q.FullBackground)="Extra";
Q.Cohort(Q.InReference)="Reference";
Q.Fold=zeros(n,1);
Q.Fold(B.frame)=B.fold;
writetable(Q,fullfile(out,'frame_screen.csv'));
save(fullfile(out,'frame_screen.mat'),'Q','profile','-v7');
end

function [M,check] = evaluateWireSweep(B,Q,frames,out)
% Evaluate only the output rows required by the fixed ROIs. Multiplying by
% the sampled linear FIR/Hilbert operator keeps the full 2500-sample depth
% transform and zero padding. Omit global peak scaling, which cancels from
% normalized Gaussian fits and 2-D amplitude ratios.
cfg=B.cfg; Z=cfg.validDepth(:);
fd=fopen(cfg.inputFile,'r','ieee-be');
assert(fd>=0,'Check the input PA file.');
guard=onCleanup(@()fclose(fd));
offsets=(-cfg.roiHalfWidth:cfg.roiHalfWidth)';
bg=(cfg.BackgroundOffsets(1):cfg.BackgroundOffsets(2))';
o=[offsets;-flip(bg);bg]; nr=numel(offsets);
pad=34; half=max(abs(o))+pad;
target=half+1+o;
I=eye(cfg.depthSamples);
H=hilbert(conv2(I(:,Z),B.kernel(:),'same'));
HR=real(H).'; HI=imag(H).';
clear H I
active=frames(Q.InGate(frames));
assert(~isempty(active),'None of the selected wire positions is in the valid depth gate.');
active=active(:);
names=B.names;
if B.doCV, names=[names "CV_"+B.names(4:9)]; end
fields={'PeakLine','PeakSample','FWHM_mm','FWHM_lines','FitR2','Converged','Edge', ...
    'SNR2D_dB','Contrast2D_dB','Peak','BGMean','BGStd','N_saft','CenterFitOffset','WirePeakOffset'};
nf=numel(active); nm=numel(names);
V=nan(nf,nm,2,numel(fields));
folder=fullfile(out,'wire_frames');
if ~isfolder(folder), mkdir(folder); end
totalTime=tic;
for ii=1:nf
    f=active(ii); center=Q.Line(f); sample=Q.Sample(f);
    filename=fullfile(folder,sprintf('frame_%03d.mat',f));
    if isfile(filename)
        F=load(filename,'scores','fields','methodNames','f','center','sample');
        nt=numel(B.names)+6*(B.doCV && Q.InReference(f));
        assert(F.f==f && F.center==center && F.sample==sample && ...
            isequal(F.fields,fields) && isequal(string(F.methodNames),names(1:nt)), ...
            'Incorrect frame checkpoint at %s',filename);
        V(ii,1:nt,:,:)=F.scores;
        continue
    end
    rows=center+(-half:half);
    assert(rows(1)>0 && rows(end)<=cfg.lines,'Wire sector intersects the angular seam.');
    assert(fseek(fd,2*8192*((f-1)*cfg.lines+rows(1)-1),'bof')==0);
    [data,n]=fread(fd,[8192,numel(rows)],'*uint16');
    assert(n==8192*numel(rows),'Incomplete acquisition.');
    rf=double(data(1:cfg.depthSamples,:).')/32768-1;
    rf(:,1:200)=0;
    cols=intersect(sample+(-cfg.roiHalfDepth:cfg.roiHalfDepth),Z);
    bc=intersect(sample+(-cfg.BackgroundHalfDepth:cfg.BackgroundHalfDepth),Z);
    allCols=union(cols,bc);
    [~,idx]=ismember(cols,allCols); [~,bi]=ismember(bc,allCols);
    A=HR(:,allCols); D=HI(:,allCols);
    if B.doCV && Q.InReference(f)
        P=[B.tables B.folds{Q.Fold(f)}];
    else
        P=B.tables;
    end
    images=zeros(nr,numel(cols),numel(P),2,'single');
    for m=1:numel(P)
        p=P{m};
        K=p.N_saft(1:numel(Z))-1;
        s=rf(target,Z); q=s.^2;
        for k=1:max(K)
            use=K>=k;
            loc=round(Z(use)+p.time_delay(use,k));
            left=rf(target-k,loc); right=rf(target+k,loc);
            s(:,use)=s(:,use)+left+right;
            q(:,use)=q(:,use)+left.^2+right.^2;
        end
        count=2*K(:).'+1;
        cf=s.^2./(q.*count); cf(q==0)=0;
        signal=s./count./reshape(p.amp_norm(1:numel(Z)),1,[]);
        y=[signal;signal.*cf];
        env=hypot(y*A,y*D);
        for mode=1:2
            sel=(mode-1)*numel(o);
            roi=env(sel+(1:nr),idx);
            images(:,:,m,mode)=single(roi);
            side=env(sel+(nr+1:numel(o)),bi);
            u=mean(side(:)); sig=std(side(:),0);
            [profile,js]=max(roi,[],2);
            [peak,jj]=max(profile);
            assert(peak>0 && sig>0 && u>0 && all(isfinite(profile)));
            [model,gof,solver]=fit(offsets,profile/peak,'gauss1');
            width=2*sqrt(log(2))*abs(model.c1);
            iz=cols(js(jj)); il=center+offsets(jj);
            edge=jj==1 || jj==nr || iz==cols(1) || iz==cols(end);
            pitch=(cfg.radius_mm+iz*cfg.dz_mm)*cfg.dTheta;
            V(ii,m,mode,:)=[il iz width*pitch width gof.rsquare solver.exitflag>0 edge ...
                20*log10(peak/sig) 20*log10(peak/u) peak u sig p.N_saft(Q.ReferenceSample(f)-p.Nsz) ...
                model.b1 offsets(jj)];
        end
    end
    scores=V(ii,1:numel(P),:,:);
    methodNames=cellstr(names(1:numel(P)));
    save([filename '.tmp.mat'], ...
        'images','scores','fields','methodNames','cols','offsets','center','sample','f','-v6');
    movefile([filename '.tmp.mat'],filename);
    if ii<=2 || mod(ii,10)==0 || ii==nf
        fprintf('Wire %d/%d (frame %d), elapsed %.1f s\n',ii,nf,f,toc(totalTime));
    end
end
M=array2table(reshape(V,[],numel(fields)),'VariableNames',fields);
[findex,mindex,cfindex]=ndgrid(1:nf,1:nm,1:2);
M.Frame=active(findex(:));
M.Method=reshape(names(mindex(:)),[],1);
M.CF=cfindex(:)==2;
M=M(isfinite(M.Peak),:);
M.ReferenceDepth_mm=Q.ReferenceDepth_mm(M.Frame);
M.Cohort=Q.Cohort(M.Frame);
M.Fold=Q.Fold(M.Frame);
M.Direction=mod(M.Frame,2);
M.CenterClipped=Q.CenterClipped(M.Frame);
M.FullBackground=Q.FullBackground(M.Frame);
M.FullROI=Q.FullROI(M.Frame);
M.BelowTwoIntervals=M.FWHM_lines<2;
M.FitOK=logical(M.Converged) & ~M.Edge & M.FitR2>=0.7 & isfinite(M.FWHM_mm);
M.Region=repmat("NearFocus",height(M),1);
M.Region(M.ReferenceDepth_mm<14.19)="Prefocal";
M.Region(M.ReferenceDepth_mm>15.795)="Postfocal";
M.TotalLines=2*M.N_saft-1;
M=movevars(M,{'Frame','Method','CF','Cohort','ReferenceDepth_mm','Region'},'Before',1);
M=sortrows(M,{'Frame','CF','Method'});
writetable(M,fullfile(out,'measurements.csv'));
check=wireControlCheck(M,B.archive);
writetable(check,fullfile(out,'control_check.csv'));
disp(check);
end

function check=wireControlCheck(M,archive)
check=table('Size',[0 6],'VariableTypes',{'string','double','double','double','double','double'}, ...
    'VariableNames',{'OriginalName','Frames','MaxWidthError_mm','MaxSNRError_dB','MaxContrastError_dB','ChangedPeaks'});
for a=["Matched" "Smoothed"]
    for cf=[false true]
        name="SAFT";
        if a=="Smoothed", name="Smoothed_SAFT"; end
        if cf, name=name+"_CF"; end
        T=M(M.Method==a & M.CF==cf & M.Cohort=="Reference",:);
        if isempty(T), continue; end
        O=archive(archive.Method==name,:);
        [ok,ind]=ismember(T.Frame,O.Frame); assert(all(ok));
        diffVals=abs(T{:,{'FWHM_mm','SNR2D_dB','Contrast2D_dB'}}-O{ind,{'FWHM_mm','SNR2D_dB','Contrast2D_dB'}});
        stats=table(name,height(T),max(diffVals(:,1)),max(diffVals(:,2)),max(diffVals(:,3)), ...
            nnz(T.PeakLine~=O.PeakLine(ind) | T.PeakSample~=O.PeakSample(ind)), ...
            'VariableNames',{'OriginalName','Frames','MaxWidthError_mm','MaxSNRError_dB','MaxContrastError_dB','ChangedPeaks'});
        check=[check;stats]; %#ok<AGROW>
    end
end
end

function [T,P]=wireComparisons(M,names)
% Summarize every fitted width, plus sensitivity checks for saturation, fit
% quality and angular sampling. Negative paired width changes mean narrowing.
stats=cell(0,15); pairs=cell(0,17);
for cf=[false true]
    for cv=[false true]
        if cv
            methods="CV_"+names(4:9);
            controls=["CV_RefitOnly" "CV_Peak50" "Matched"];
        else
            methods=names;
            controls=["Smoothed" "Peak50" "Matched"];
        end
        groups=["Complete" "Reference" "Extra" "Edge" "AllInGate" "FullROI" "Unclipped" "Even" "Odd"];
        if cv, groups=["Reference" "FullROI" "Unclipped" "Even" "Odd"]; end
        for method=methods
            A=M(M.Method==method & M.CF==cf,:);
            if isempty(A), continue; end
            good=A.FullROI & ~A.CenterClipped & A.FitOK & ~A.BelowTwoIntervals;
            base=cell(size(controls));
            for j=1:numel(controls)
                R=M(M.Method==controls(j) & M.CF==cf,:);
                [found,ord]=ismember(A.Frame,R.Frame);
                assert(all(found),'Missing paired results.');
                base{j}=R(ord,:);
            end
            for group=groups
                switch group
                    case "Complete", keep=A.FullBackground;
                    case "AllInGate", keep=true(height(A),1);
                    case "FullROI", keep=A.FullROI;
                    case "Unclipped", keep=A.FullBackground & ~A.CenterClipped;
                    case "Even", keep=A.FullBackground & A.Direction==0;
                    case "Odd", keep=A.FullBackground & A.Direction==1;
                    otherwise, keep=A.Cohort==group;
                end
                if ~any(keep), continue; end
                for region=["All" "Prefocal" "NearFocus" "Postfocal"]
                    use=keep & (region=="All" | A.Region==region);
                    if ~any(use), continue; end
                    w=A.FWHM_mm(use);
                    stats(end+1,:)={group,region,cf,method,nnz(use),median(w), ...
                        median(A.SNR2D_dB(use)),median(A.Contrast2D_dB(use)), ...
                        median(A.TotalLines(use)),nnz(use & A.BelowTwoIntervals), ...
                        nnz(use & ~A.FitOK),nnz(use & A.CenterClipped),nnz(use & ~A.FullROI), ...
                        prctile(w,25),prctile(w,75)}; %#ok<AGROW>
                    for j=1:numel(controls)
                        if controls(j)==method, continue; end
                        R=base{j};
                        dw=100*(A.FWHM_mm./R.FWHM_mm-1);
                        ds=A.SNR2D_dB-R.SNR2D_dB;
                        dc=A.Contrast2D_dB-R.Contrast2D_dB;
                        sampled=use & ~A.BelowTwoIntervals & ~R.BelowTwoIntervals;
                        strict=use & good & R.FitOK & ~R.BelowTwoIntervals;
                        pairs(end+1,:)={group,region,cf,method,controls(j),nnz(use), ...
                            median(dw(use)),median(ds(use)),median(dc(use)), ...
                            nnz(use & dw < -1e-5),nnz(use & ds>1e-6),nnz(use & dc>1e-6), ...
                            nnz(sampled),median(dw(sampled)),nnz(strict),median(dw(strict)), ...
                            median(A.FWHM_mm(use)-R.FWHM_mm(use))}; %#ok<AGROW>
                    end
                end
            end
        end
    end
end
T=cell2table(stats,'VariableNames',{'Group','Region','CF','Method','Frames','FWHM_mm', ...
    'SNR_dB','Contrast_dB','TotalLines','BelowTwo','FitFlag','CenterClipped','TruncatedROI','WidthQ25_mm','WidthQ75_mm'});
P=cell2table(pairs,'VariableNames',{'Group','Region','CF','Method','Baseline','Frames','WidthChange_pct', ...
    'SNRChange_dB','ContrastChange_dB','Narrower','HigherSNR','HigherContrast', ...
    'BothSampled','SampledWidthChange_pct','StrictPairs','StrictWidthChange_pct','WidthChange_mm'});
end

function plotWireApertures(M,B,out)
% Bins are for display only. The summary and paired tests use individual frames.
X=M(M.FullBackground & ~startsWith(M.Method,"CV_"),:);
if isempty(X), return; end
methods=B.names;
colors=[.39 .42 .47; .66 .57 .43; .08 .32 .63; .40 .22 .59; .02 .50 .35; ...
        .86 .29 .11; .83 .56 .07; .62 .18 .40; .18 .61 .74];
labels=["Lateral FWHM (mm)" "SNR (dB)" "Contrast (dB)"];
fields=["FWHM_mm" "SNR2D_dB" "Contrast2D_dB"];
bins=6.25:0.5:20.75;
depth=bins(1:end-1)+0.25;
fig=figure('Color','w','Visible','off','Position',[50 50 1460 1000]);
closer=onCleanup(@()close(fig));
L=tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
for r=1:3
    for col=1:2
        ax=nexttile(L); hold(ax,'on');
        h=gobjects(1,numel(methods));
        for j=[1 2 3 4 8 9 7 6 5]
            T=X(X.Method==methods(j) & X.CF==(col==2),:);
            idx=discretize(T.ReferenceDepth_mm,bins);
            v=accumarray(idx,T.(fields(r)),[numel(depth),1],@median,NaN);
            style='-';
            if ismember(j,[2 4 9]), style='--'; end
            h(j)=plot(ax,depth,v,style,'Color',colors(j,:),'LineWidth',1.35+1.4*(j==5), ...
                'Marker','.','MarkerSize',8,'DisplayName',methods(j));
        end
        xline(ax,15,':','Color',[.24 .28 .33],'HandleVisibility','off');
        if r==1
            if col==1
                title(ax,'SAFT');
                lg=legend(ax,h,'NumColumns',9,'Box','off','FontSize',11);
                lg.Layout.Tile='north';
            else
                title(ax,'SAFT-CF    |    Dotted curve marks two A-line intervals');
                plot(ax,depth,2*(B.cfg.radius_mm+depth)*B.cfg.dTheta,':k','LineWidth',1.6);
            end
        end
        grid(ax,'on'); ax.GridAlpha=.10; ax.FontSize=10;
        ylabel(ax,labels(r)); xlim(ax,[6.25 20.75]);
        if r==3, xlabel(ax,'Depth from probe surface (mm)'); end
    end
end
title(L,sprintf('Single wire   |   %d complete backgrounds   |   medians in 0.5 mm bins', ...
    numel(unique(X.Frame))),'FontSize',16);
exportgraphics(fig,fullfile(out,'performance_by_depth.png'),'Resolution',150);
end

function plotWireExamples(M,B,out)
% Nearest available depths chosen before looking at image quality.
X=M(M.Method=="Peak50" & M.CF & M.FullROI,:);
if isempty(X), X=M(M.Method=="Peak50" & M.CF,:); end
[~,ids]=min(abs(X.ReferenceDepth_mm-[9 15 18.5]),[],1);
X=X(unique(ids,'stable'),:);
fig=figure('Color','w','Visible','off','Position',[20 20 1670 170+200*height(X)]);
closer=onCleanup(@()close(fig));
L=tiledlayout(fig,height(X),numel(B.names),'TileSpacing','compact','Padding','compact');
for a=1:height(X)
    f=X.Frame(a);
    F=load(fullfile(out,'wire_frames',sprintf('frame_%03d.mat',f)));
    assert(isequal(string(F.methodNames(1:numel(B.names))),B.names));
    peak=max(F.images(:,:,1:numel(B.names),2),[],'all');
    z=(F.cols-F.sample)*B.cfg.dz_mm;
    x=(F.offsets-F.scores(1,2,2,15))*(B.cfg.radius_mm+F.sample*B.cfg.dz_mm)*B.cfg.dTheta;
    for j=1:numel(B.names)
        ax=nexttile(L);
        im=double(F.images(:,:,j,2)).'/double(peak);
        imagesc(ax,x,z,20*log10(max(im,1e-8)),[-40 0]);
        xlim(ax,[-1.5 1.5]); ylim(ax,[-.4 .4]);
        ax.FontSize=10; xticks(ax,[-1 0 1]); yticks(ax,[-.3 0 .3]);
        if a==1, title(ax,B.names(j),'FontSize',12); end
        if j==1, ylabel(ax,sprintf('Frame %d\n%.2f mm',f,X.ReferenceDepth_mm(a)));
        else, yticklabels(ax,{}); end
        xlabel(ax,sprintf('%.3f mm',F.scores(1,j,2,3)),'FontSize',10);
    end
end
colormap(fig,hot(256));
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='dB relative to the strongest method in each row';
title(L,'SAFT-CF wire images    |    Lateral FWHM below each image','FontSize',16);
xlabel(L,'Lateral offset from the Matched CF peak (mm) and depth offset from the original peak (mm)','FontSize',12);
exportgraphics(fig,fullfile(out,'wire_examples.png'),'Resolution',140);
end

function plotWireValidation(P,out)
% Each cell is the median of differences paired within frame. All candidates
% and the fixed-aperture control use the same fold-specific delay fit.
S=P(P.Group=="Reference" & P.Baseline=="CV_RefitOnly",:);
if isempty(S), return; end
methods=["Peak50" "Peak25" "Energy95" "Stable" "Split"];
regions=["All" "Prefocal" "NearFocus" "Postfocal"];
labels=["All" "Before" "Focus" "Beyond"];
measure=["WidthChange_pct" "SNRChange_dB" "ContrastChange_dB"];
head=["Lateral FWHM (%)" "SNR (dB)" "Contrast (dB)"];
modes=["SAFT" "SAFT-CF"];
fig=figure('Color','w','Visible','off','Position',[20 20 1480 780]);
closer=onCleanup(@()close(fig));
L=tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
for k=1:2
    for r=1:3
        ax=nexttile(L); hold(ax,'on');
        for j=1:numel(regions)
            for i=1:numel(methods)
                sel=S.Method=="CV_"+methods(i) & S.Region==regions(j) & S.CF==(k==2);
                value=S.(measure(r))(sel);
                if isempty(value), continue; end
                if abs(value)<0.005, value=0; end
                limits=[10 2 2]; gain=value/limits(r);
                if r==1, gain=-gain; end
                ink=[.05 .47 .37];
                if gain<0, ink=[.84 .32 .14]; end
                shade=.08+.62*min(abs(gain),1);
                color=1-shade*(1-ink);
                rectangle(ax,'Position',[j-.49 i-.48 .98 .96],'FaceColor',color,'EdgeColor','none');
                text(ax,j,i,sprintf('%+.2f',value),'HorizontalAlignment','center', ...
                    'FontSize',12,'Color',[.04 .12 .19],'FontWeight','bold');
            end
        end
        set(ax,'YDir','reverse','XAxisLocation','top','XLim',[.5 4.5],'YLim',[.5 5.5], ...
            'XTick',1:4,'YTick',1:5,'XTickLabel',labels,'YTickLabel',methods, ...
            'FontSize',11,'TickLength',[0 0],'Box','off');
        title(ax,modes(k)+"   |   "+head(r),'FontSize',13);
    end
end
title(L,sprintf('Held-out depths   |   %d frames   |   median paired change from RefitOnly',max(S.Frames)),'FontSize',17);
subtitle(L,'Green indicates narrower FWHM or higher SNR and contrast. All focal-band center traces hit the ADC limit.','FontSize',12);
xlabel(L,'Before < 14.19 mm      |      Focus 14.19 to 15.795 mm      |      Beyond > 15.795 mm', ...
    'FontSize',12,'Interpreter','none');
exportgraphics(fig,fullfile(out,'held_out_depths.png'),'Resolution',145);
end

function plotWireSampling(M,Q,B,out)
% N_saft counts the central A-line and one side. Save every depth row.
z=B.cfg.validDepth(:)*B.cfg.dz_mm;
K=zeros(numel(z),numel(B.names));
for j=1:numel(B.names), K(:,j)=B.tables{j}.N_saft(1:numel(z)); end
T=array2table([z K],'VariableNames',["Depth_mm" B.names]);
writetable(T,fullfile(out,'N_saft_by_depth.csv'));
fig=figure('Color','w','Visible','off','Position',[20 20 1320 820]);
closer=onCleanup(@()close(fig));
L=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(L); hold(ax,'on');
green=[.01 .46 .35]; orange=[.81 .26 .07]; blue=[.13 .37 .64];
sel=ismember(Q.Frame,M.Frame);
others=~sel;
plot(ax,Q.Frame(others),Q.UngatedDepth_mm(others),'.','Color',[.59 .62 .66],'DisplayName','Outside selection');
plot(ax,Q.Frame(sel & Q.FullBackground),Q.UngatedDepth_mm(sel & Q.FullBackground),'.', ...
    'Color',green,'MarkerSize',9,'DisplayName','Full background');
plot(ax,Q.Frame(sel & ~Q.FullBackground),Q.UngatedDepth_mm(sel & ~Q.FullBackground),'o', ...
    'Color',orange,'DisplayName','Short background');
yline(ax,z([1 end]),':k','HandleVisibility','off');
legend(ax,'Box','off','Location','northeast');
grid(ax,'on'); xlabel(ax,'Acquisition frame'); ylabel(ax,'Ungated peak depth (mm)');
title(ax,'Wire position and reconstruction limits');
ax=nexttile(L); hold(ax,'on');
h=plot(ax,z,K(:,[2 6 7 8 9 5]),'LineWidth',1.3);
h(1).Color=blue; h(5).LineStyle='--'; h(6).Color=green; h(6).LineWidth=2.2;
xline(ax,15,':k','HandleVisibility','off');
legend(ax,h,["Matched" B.names([6 7 8 9 5])],'NumColumns',3,'Box','off');
grid(ax,'on'); xlim(ax,z([1 end])); xlabel(ax,'Depth (mm)'); ylabel(ax,'N_{saft}');
title(ax,'Total A-lines = 2 N_{saft} - 1');
for cf=[false true]
    ax=nexttile(L); hold(ax,'on');
    A=M(M.Method=="Peak50" & M.CF==cf & M.FullBackground,:);
    for sat=[false true]
        use=A.CenterClipped==sat;
        color=blue; label='Below ADC limit';
        if sat, color=orange; label='At ADC limit'; end
        scatter(ax,A.ReferenceDepth_mm(use),A.FWHM_lines(use),22,color,'filled','DisplayName',label);
    end
    yline(ax,2,'--k','HandleVisibility','off');
    xline(ax,[14.19 15.795],':k','HandleVisibility','off');
    xlim(ax,z([1 end])); grid(ax,'on'); ylabel(ax,'FWHM (A-line intervals)'); xlabel(ax,'Depth (mm)');
    mode="SAFT"; if cf, mode="SAFT-CF"; end
    title(ax,sprintf('Peak50 %s   |   %d of %d widths below two intervals',mode,nnz(A.BelowTwoIntervals),height(A)));
    legend(ax,'Location','best','Box','off');
end
title(L,'Wire coverage, aperture and angular sampling','FontSize',16);
exportgraphics(fig,fullfile(out,'sampling_and_aperture.png'),'Resolution',145);
end

function [results,runDir] = uncompensatedSweep(here,cfg,geometry)
% Match the three reconstructions in PAelastography_SAFT_demo. Use the
% existing wire FIR, lateral gauss1 fit and both definitions of background.
assert(cfg.DelayMultiplier==1 && cfg.MaxNeighborsPerSide==250, ...
    'This comparison uses both tables as stored. Use LegacyIdeal=true for custom geometry.');
peakFile = fullfile(here,'SAFT_param_peak50.mat');
P = load(peakFile,'SAFT_param','peak50');
peak50 = P.SAFT_param;
meta = P.peak50;
assert(strcmp(meta.method,'Peak50') && meta.linesPerTurn==cfg.lines && ...
    meta.fs_Hz==cfg.fs_Hz && meta.rotationRadius_mm==cfg.radius_mm && ...
    meta.soundSpeed_m_s==cfg.soundSpeed_m_s && meta.depthSamples==cfg.depthSamples && ...
    meta.focalDepth_mm==cfg.focalDepth_mm && abs(peak50.dr-cfg.dz_mm)<1e-10 && ...
    geometry.Nsz==peak50.Nsz && geometry.Nez==peak50.Nez,'Calibration grid mismatch.');
cfg.methodNames = ["Conventional","Geometric","Peak50"];
cfg.beamformer = 'batchSAFT without compensation or peak scaling';
cfg.plottedMethod = 'Peak50';
cfg.validDepth = (geometry.Nsz+1):(geometry.Nez-1);
valid = cfg.validDepth;
assert(2*cfg.BackgroundHalfDepth+1<=numel(valid),'Background is too tall.');
tables = {[],geometry,peak50};
for m=2:3
    p=tables{m};
    grid=(p.Nsz+1:p.Nez).';
    N=double(p.N_saft(:));
    assert(numel(N)==numel(grid) && all(N>=1 & N==fix(N)) && ...
        max(N)-1<=size(p.time_delay,2) && max(N)-1<cfg.lines/2,'Invalid aperture.');
    src=round(grid+p.time_delay);
    use=(1:size(p.time_delay,2))<N;
    assert(all(src(use)>=1 & src(use)<=cfg.depthSamples),'Invalid active delay.');
end
edges=cfg.passband_Hz/(cfg.fs_Hz/2);
kernel=fir2(cfg.filterOrder,[0 edges(1) edges(1) edges(2) edges(2) 1],[0 0 1 1 0 0]);
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
runDir=fullfile(here,'wire_phantom_linear',['uncompensated_' stamp]);
[ok,msg,id]=mkdir(runDir);
assert(ok && isempty(id),'Cannot create comparison folder. %s',msg);
mkdir(fullfile(runDir,'frames'));
if cfg.RenderFrames, mkdir(fullfile(runDir,'reconstructions')); end
if cfg.SaveEnvelopes, mkdir(fullfile(runDir,'envelopes')); end
copyfile(fullfile(here,'run_wirephantom_SAFT_linear.m'), ...
    fullfile(runDir,'run_wirephantom_SAFT_linear.m.txt'));
save(fullfile(runDir,'settings.mat'),'cfg','geometry','peak50','peakFile','kernel');
fprintf('Uncompensated wire comparison in %s\n',runDir);

% Pass 1. Save linear data first. The common gain is unknown until every
% frame has been processed. Never scale an individual image to its peak.
n=numel(cfg.Frames);
metrics=cell(n,3);
peaks69=cell(n,1);
maxPositiveRF=nan(n,69);
offsets=(-cfg.roiHalfWidth:cfg.roiHalfWidth).';
span=min(cfg.lines/2-1,cfg.BackgroundOffsets(2)+10);
viewOffsets=-span:span;
globalPeak=0;
for k=1:n
    frame=cfg.Frames(k);
    acquisition=ReadFilePAUS(char(cfg.DataFolder),frame,cfg.fileID);
    input=double(acquisition{1}(1:cfg.depthSamples,:).');
    clear acquisition
    input(:,1:200)=0;
    assert(isequal(size(input),[cfg.lines cfg.depthSamples]) && all(isfinite(input(:))), ...
        'Unexpected input at frame %d.',frame);
    original=zeros(size(input));
    original(:,valid)=input(:,valid);
    conventional=linearEnvelope(original,kernel);

    % Use the known wire trajectory only to narrow the depth search. The
    % common ROI anchor is the measured conventional peak in this frame.
    anchor=find(meta.frame==frame,1);
    search=valid;
    if ~isempty(anchor)
        search=intersect(valid,meta.wireSample(anchor)+(-cfg.roiHalfDepth:cfg.roiHalfDepth));
    end
    [line,sample]=findPeak(conventional,search);
    rows=mod(line-1+offsets,cfg.lines)+1;
    cols=intersect(sample+(-cfg.roiHalfDepth:cfg.roiHalfDepth),valid);
    side=sideRegions(line,sample,cfg);
    viewLines=mod(line-1+viewOffsets,cfg.lines)+1;
    half=max(120,cfg.BackgroundHalfDepth+8);
    viewSamples=intersect(sample+(-half:half),valid);
    viewSize=[numel(viewLines) numel(viewSamples) 3];
    rf=zeros(viewSize); env=zeros(viewSize);
    rfSum=zeros(viewSize); envSum=zeros(viewSize);
    profiles=cell(1,3);
    if cfg.SaveEnvelopes
        fullRF=zeros(cfg.lines,numel(valid),3,'single');
        fullEnvelope=zeros(size(fullRF),'single');
    end
    u=sample-geometry.Nsz;
    v=struct('centerLine',line,'centerSample',sample,'N_saft',peak50.N_saft(u), ...
        'samples',intersect(sample+(-cfg.RFHalfWindow:cfg.RFHalfWindow),valid));
    fc=cfg; fc.Frame=frame;
    [peaks69{k},window69]=measurePositivePeaks69(input,v,fc);
    maxPositiveRF(k,:)=peaks69{k}.MaxPositiveRF.';
    centerClipped=any(window69(35,:)<=-1 | window69(35,:)>=1-1/32768);

    for m=1:3
        if m==1
            signal=original; summed=original;
            E=conventional; S=conventional;
            N=1;
        else
            % False disables legacy compensation AND independent peak scaling.
            [~,signal,weighted,summed]=batchSAFT(input,tables{m},false);
            if cfg.UseCF, signal=weighted; end
            clear weighted
            E=linearEnvelope(signal,kernel);
            S=linearEnvelope(summed,kernel);
            N=tables{m}.N_saft(u);
        end
        globalPeak=max(globalPeak,max(E(:,valid),[],'all'));
        rf(:,:,m)=signal(viewLines,viewSamples);
        env(:,:,m)=E(viewLines,viewSamples);
        rfSum(:,:,m)=summed(viewLines,viewSamples);
        envSum(:,:,m)=S(viewLines,viewSamples);
        if cfg.SaveEnvelopes
            fullRF(:,:,m)=single(signal(:,valid));
            fullEnvelope(:,:,m)=single(E(:,valid));
        end
        % This is the original linear analysis. The peak division inside
        % gauss1 conditions the solver only. Absolute amplitudes stay intact.
        [r,profiles{m}]=measureWire(E,rows,cols,offsets,frame,cfg.methodNames(m),cfg,side);
        r.ReferenceDepth_mm=sample*cfg.dz_mm;
        r.N_saft=N;
        r.TotalLines=2*N-1;
        r.Peak50Calibrated=meta.calibrated(u);
        r.CenterClipped=centerClipped;
        r.ROICropped=numel(cols)<2*cfg.roiHalfDepth+1;
        r.PeakAbsRF=max(abs(signal(rows,cols)),[],'all');
        r.ROIMean=mean(E(rows,cols),'all');
        r.ROIRMS=sqrt(mean(E(rows,cols).^2,'all'));
        r.SumPeakEnvelope=max(S(rows,cols),[],'all');
        r.SumROIRMS=sqrt(mean(S(rows,cols).^2,'all'));
        r.SumPeakAbsRF=max(abs(summed(rows,cols)),[],'all');
        metrics{k,m}=r;
    end
    file=fullfile(runDir,'frames',sprintf('frame_%03d.mat',frame));
    methodNames=cfg.methodNames;
    save(file,'frame','methodNames','line','sample','viewLines','viewOffsets','viewSamples', ...
        'rf','env','rfSum','envSum','profiles','window69','-v7');
    if cfg.SaveEnvelopes
        save(fullfile(runDir,'envelopes',sprintf('linear_%03d.mat',frame)), ...
            'frame','methodNames','fullRF','fullEnvelope','valid','-v7');
    end
    fprintf('Frame %d (%d/%d), conventional depth %.3f mm\n',frame,k,n,sample*cfg.dz_mm);
end
assert(isfinite(globalPeak) && globalPeak>0,'No positive reference amplitude.');
cfg.globalPeak=globalPeak;
cfg.globalReference='Maximum linear envelope across all valid pixels, methods and requested frames';
save(fullfile(runDir,'settings.mat'),'cfg','globalPeak','-append');

% One global reference, no clipping before the comparison. Subtract the
% log of the LINEAR background standard deviation or mean, never the
% standard deviation or mean of a clipped dB image. These differences
% reproduce the amplitude ratios in measureWire, including its eps guard.
M=struct2table(vertcat(metrics{:}));
M.PeakNormalized=M.PeakEnvelope/globalPeak;
M.Peak_dB=20*log10(M.PeakNormalized);
toDB=@(x) 20*log10(max(x,eps)/globalPeak);
M.Background2DStd_dB=toDB(M.Background2DStd);
M.Background2DMean_dB=toDB(M.Background2DMean);
M.SNR2D_dB=M.Peak_dB-M.Background2DStd_dB;
M.Contrast2D_dB=M.Peak_dB-M.Background2DMean_dB;
M.SNR_dB=M.Peak_dB-toDB(M.BackgroundStd);
M.Contrast_dB=M.Peak_dB-toDB(M.BackgroundMean);
assert(max(abs(M.SNR2D_dB-20*log10(M.SNR2D_linear)))<1e-8 && ...
    max(abs(M.Contrast2D_dB-20*log10(M.Contrast2D_linear)))<1e-8, ...
    'Global scaling changed a linear ratio.');

% Metrics are stacked in method-major order. Retain acquisition order
% in the MAT arrays, including repeated depths. Sort only the CSV/plots.
fields={'PeakEnvelope','PeakAbsRF','ROIMean','ROIRMS','SumPeakEnvelope', ...
    'SumPeakAbsRF','SumROIRMS','TotalLines','N_saft','PeakNormalized','Peak_dB', ...
    'FWHM_mm','FWHM_lines','SNR2D_dB','Contrast2D_dB','SNR_dB','Contrast_dB'};
D=struct('frame',cfg.Frames(:),'depth_mm',M.ReferenceDepth_mm(1:n), ...
    'methods',cfg.methodNames,'globalPeak',globalPeak,'offsets',-34:34, ...
    'maxPositiveRF',maxPositiveRF,'centerClipped',M.CenterClipped(1:n));
C=table(D.frame,D.depth_mm,D.centerClipped,M.Peak50Calibrated(1:n), ...
    'VariableNames',{'Frame','Depth_mm','CenterClipped','Peak50Calibrated'});
for j=1:numel(fields)
    name=fields{j};
    data=reshape(M.(name),n,3);
    D.(name)=data;
    for m=1:3
        C.(cfg.methodNames(m)+"_"+name)=data(:,m);
    end
end
C.Peak50VsGeometricFWHM_pct=100*(D.FWHM_mm(:,3)./D.FWHM_mm(:,2)-1);
C.Peak50VsGeometricSNR_dB=D.SNR2D_dB(:,3)-D.SNR2D_dB(:,2);
C.Peak50VsGeometricContrast_dB=D.Contrast2D_dB(:,3)-D.Contrast2D_dB(:,2);
summary=table(cfg.methodNames(:),median(D.PeakEnvelope,1).',median(D.FWHM_mm,1).', ...
    median(D.SNR2D_dB,1).',median(D.Contrast2D_dB,1).',sum(D.FWHM_lines<2,1).', ...
    'VariableNames',{'Method','MedianPeak','MedianFWHM_mm','MedianSNR2D_dB', ...
    'MedianContrast2D_dB','BelowTwoIntervals'});
measurements=sortrows(M,{'Frame','Method'});
comparison=sortrows(C,{'Depth_mm','Frame'});
depthData=D;
positivePeaks69=vertcat(peaks69{:});
writetable(measurements,fullfile(runDir,'measurements.csv'));
writetable(comparison,fullfile(runDir,'comparison_by_depth.csv'));
writetable(summary,fullfile(runDir,'summary.csv'));
writetable(positivePeaks69,fullfile(runDir,'positive_peaks_69.csv'));
save(fullfile(runDir,'depth_data.mat'),'depthData','comparison','measurements', ...
    'positivePeaks69','globalPeak','summary','cfg','-v7');
results=struct('depthData',D,'measurements',measurements,'comparison',comparison, ...
    'summary',summary,'cfg',cfg,'runDir',runDir,'globalPeak',globalPeak);
disp(summary);
plotSweepTrends(D,cfg,runDir);
plotDepthMaps(D,cfg,runDir);

% Pass 2. Store normalized linear and unclipped log images separately
% alongside each unscaled wire region. Only imagesc applies the 45 dB floor.
for k=1:n
    frame=cfg.Frames(k);
    file=fullfile(runDir,'frames',sprintf('frame_%03d.mat',frame));
    A=load(file,'env','viewSamples','viewOffsets','profiles','sample');
    envNormalized=A.env./globalPeak;
    envDB=20*log10(max(envNormalized,realmin));
    frameMetrics=M(k+(0:2)*n,:);
    save(file,'envNormalized','envDB','globalPeak','frameMetrics','-append');
    if cfg.RenderFrames
        plotSweepFrame(A,envDB,frameMetrics,cfg,runDir);
    end
end
fprintf('Global envelope peak %.8g. Saved results to %s\n',globalPeak,runDir);
end

function plotSweepTrends(D,cfg,runDir)
% Every acquisition is a point, including ADC-limit hits and repeated depths.
fields={{'PeakEnvelope','ROIRMS','SumPeakEnvelope','SumROIRMS'}, ...
    {'FWHM_mm','SNR2D_dB','Contrast2D_dB','Peak_dB','SNR_dB','Contrast_dB'}};
titles={{'Wire peak','Wire ROI RMS','Coherent sum peak','Coherent sum ROI RMS'}, ...
    {'Lateral FWHM (mm)','SNR, side regions (dB)','Contrast, side regions (dB)', ...
    'Peak relative to global maximum (dB)','SNR, axial background (dB)','Contrast, axial background (dB)'}};
headings={'Linear envelope amplitudes before global normalization','Wire performance by depth'};
paths={'amplitude_by_depth.png','performance_by_depth.png'};
colors=[.34 .37 .41; .05 .36 .72; .89 .31 .06];
names=sweepLabels(cfg);
for page=1:2
    fig=figure('Name',headings{page},'Color','w','Position',[45 45 1400 810]);
    L=tiledlayout(fig,2,numel(fields{page})/2,'Padding','compact','TileSpacing','compact');
    title(L,sprintf('%s (%d frames)',headings{page},numel(D.frame)));
    for j=1:numel(fields{page})
        ax=nexttile(L); hold(ax,'on');
        Y=D.(fields{page}{j});
        h=gobjects(3,1);
        for m=1:3
            h(m)=scatter(ax,D.depth_mm,Y(:,m),15,colors(m,:),'filled','MarkerFaceAlpha',.72);
        end
        if min(D.depth_mm)<cfg.focalDepth_mm && max(D.depth_mm)>cfg.focalDepth_mm
            xline(ax,cfg.focalDepth_mm,':k','HandleVisibility','off');
        end
        grid(ax,'on'); title(ax,titles{page}{j});
        if page==1, ylabel(ax,'Linear amplitude'); end
        if j==1
            lg=legend(ax,h,names,'Orientation','horizontal','Box','off');
            lg.Layout.Tile='north';
        end
    end
    xlabel(L,'Conventional wire depth from probe surface (mm)');
    exportgraphics(fig,fullfile(runDir,paths{page}),'Resolution',160);
end
end

function labels=sweepLabels(cfg)
labels=["Conventional PA","Geometric SAFT","Peak50 SAFT"];
if cfg.UseCF, labels(2:3)=labels(2:3)+"-CF"; end
end

function plotSweepFrame(A,envDB,T,cfg,runDir)
% Same color and profile scales, including across different frames.
fig=figure('Visible','off','Color','w','Position',[30 40 1370 920]);
cleanup=onCleanup(@()close(fig));
L=tiledlayout(fig,3,3,'Padding','compact','TileSpacing','compact');
title(L,sprintf('Frame %d at %.3f mm, one reference across the sweep', ...
    T.Frame(1),T.ReferenceDepth_mm(1)));
names=sweepLabels(cfg);
limits=[-cfg.displayRange_dB 0];
side=A.profiles{1}.background2D;
tangent=linspace(-2.5,2.5,301);
radial=linspace(-0.7,0.7,101);
[x,y]=meshgrid(tangent,radial);
rc=cfg.radius_mm+A.sample*cfg.dz_mm;
aq=atan2(x,rc+y)/cfg.dTheta;
sq=(hypot(x,rc+y)-cfg.radius_mm)/cfg.dz_mm;
for m=1:3
    ax=nexttile(L,m);
    imagesc(ax,A.viewOffsets,A.viewSamples*cfg.dz_mm,envDB(:,:,m).',limits);
    colormap(ax,gray(256)); hold(ax,'on');
    for start=[-cfg.BackgroundOffsets(2) cfg.BackgroundOffsets(1)]
        rect=[start-.5 (side.samples(1)-.5)*cfg.dz_mm numel(side.left) numel(side.samples)*cfg.dz_mm];
        rectangle(ax,'Position',rect,'EdgeColor',[.05 .97 .91],'LineWidth',1.3);
    end
    title(ax,names(m)); xlabel(ax,'A-line offset');
    if m==1, ylabel(ax,'Depth (mm)'); end
    if m==3, cb=colorbar(ax); cb.Label.String='dB'; end
    ax=nexttile(L,m+3);
    % Interpolate linear, unscaled data inside the acquired region.
    cart=interp2(A.viewOffsets,A.viewSamples,A.env(:,:,m).',aq,sq,'linear',0);
    imagesc(ax,tangent,radial,20*log10(max(cart./cfg.globalPeak,realmin)),limits);
    axis(ax,'image','xy'); colormap(ax,hot(256));
    title(ax,sprintf('SNR %.2f dB, contrast %.2f dB',T.SNR2D_dB(m),T.Contrast2D_dB(m)));
    xlabel(ax,'Tangential offset (mm)');
    if m==1, ylabel(ax,'Radial offset (mm)'); end
    if m==3, cb=colorbar(ax); cb.Label.String='dB'; end
    ax=nexttile(L,m+6); q=A.profiles{m};
    plot(ax,q.lateral_mm,q.profile/cfg.globalPeak,'.','MarkerSize',10); hold(ax,'on');
    plot(ax,q.lateral_mm,q.fitCurve/cfg.globalPeak,'LineWidth',1.5);
    grid(ax,'on'); xlim(ax,[-4 4]); ylim(ax,[0 1.1]);
    title(ax,sprintf('FWHM %.3f mm, R^2 %.3f',T.FWHM_mm(m),T.FitR2(m)));
    xlabel(ax,'Tangential offset (mm)');
    if m==1, ylabel(ax,'Fraction of global peak'); end
end
exportgraphics(fig,fullfile(runDir,'reconstructions',sprintf('frame_%03d.png',T.Frame(1))), ...
    'Resolution',135);
end

function [R,out]=compare_wirephantom_axial(here,opt)
% Run through run_wirephantom_SAFT_linear(CompareAxial=true).
% To regenerate plots, use run_wirephantom_SAFT_linear(AxialRun=runFolder).
% Inputs: 112221PAUS.bin, SAFT_param*.mat, PA_filter.mat, and frozen
% gain/ROI files in wire_phantom_linear/envelope_gain/20261224_172740_720.
% Each output env is [A-line, valid fast-time sample, method]. All metrics
% use linear, gain-corrected envelopes. Only the displays are log-compressed.
% The depth-independent magnitude proxy is the same as in the lambda sweep.
% Kou et al., Photoacoustics 39 (2024) 100640, Sec. 3.2, pp. 6-7.
% The approximate PA spectral slope includes source and system effects.
% Phase is preserved. No second division by i*omega.
if nargin==1
    out=here; D=load(fullfile(out,'results.mat'),'R'); R=D.R;
    plotAxialComparison(R,out,true);
    return
end
root=fullfile(here,'wire_phantom_linear');
src=fullfile(root,'envelope_gain','20261224_172740_720');
S=load(fullfile(src,'source_settings.mat'),'cfg','peak50','geometry');
c=S.cfg; c.inputFile=fullfile(opt.DataFolder,'112221PAUS.bin');
c.Frames=opt.Frames; c.passband_Hz=[5 20]*1e6; c.displayRange_dB=50;
c.BackgroundOffsets=opt.BackgroundOffsets; c.BackgroundHalfDepth=opt.BackgroundHalfDepth;
assert(c.BackgroundOffsets(1)>c.roiHalfWidth && diff(c.BackgroundOffsets)>0 && ...
    c.BackgroundOffsets(2)<c.lines/2,'Select side ROIs outside the wire region.');
assert(c.RFHalfWindow==opt.RFHalfWindow,'Keep the calibrated RF window for clipping checks.');
assert(isfile(c.inputFile),'Cannot find the recorded wire acquisition.');
G=load(fullfile(src,'calibration.mat'),'C','valid','methods');
roi=readtable(fullfile(src,'paired_amplitudes.csv'),'VariableNamingRule','preserve');
Q=load(fullfile(here,'SAFT_param.mat'),'SAFT_param'); geo=Q.SAFT_param;
assert(isequaln(geo.N_saft,S.geometry.N_saft) && isequaln(geo.time_delay,S.geometry.time_delay));
Q=load(fullfile(here,'SAFT_param_peak50.mat'),'SAFT_param'); p=Q.SAFT_param;
assert(isequaln(p.N_saft,S.peak50.N_saft) && isequaln(p.time_delay,S.peak50.time_delay));
F=load(fullfile(here,'PA_filter.mat'),'filter');
kernel=fir2(F.filter.n,F.filter.f,F.filter.m);
assert(numel(kernel)==261 && max(abs(kernel(:).'-fir2(260,[0 5 5 20 20 90]/90,[0 0 1 1 0 0])))<1e-10,...
    'Expected 5-20 MHz Filter A at 180 MHz.');
valid=double(G.valid(:).'); z=valid*c.dz_mm;
assert(c.fs_Hz==180e6 && c.lines==1000 && c.depthSamples==2500 && ...
    isequal(valid,double(c.validDepth(:).')) && isequal(valid,p.Nsz+1:p.Nez-1));
gainCF=double(G.C.gain(:,string(G.methods)=="Peak50_CF")).';
gainPA=double(G.C.gain(:,string(G.methods)=="Conventional")).';
gainGeo=double(G.C.gain(:,string(G.methods)=="Geometric_CF")).';
assert(all([numel(gainCF),numel(gainPA),numel(gainGeo)]==numel(valid)));
frames=opt.Frames(:); n=numel(frames);
[ok,ix]=ismember(frames,roi.Frame);
assert(n>0 && all(ok) && numel(unique(frames))==n,'Use distinct frames from 50:300.');
roi=roi(ix,:);
M=makeInverse(c.fs_Hz,8192,[0.005 0.015]);
methods=["Conventional","GeometricCF","Peak50","BandOnly","OptionA","OptionB"];
labels=["Conventional","Geometric CF","Peak50-CF","Bandpass only","A  (0.005)","B  (0.015)"];
c.methodNames=methods; c.beamformer='Conventional or SAFT-CF with frozen envelope gain';
nm=numel(methods); nv=numel(valid);
out=fullfile(root,'axial_comparison',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out);
if opt.SaveEnvelopes, mkdir(fullfile(out,'frames')); end
copyfile(fullfile(here,'run_wirephantom_SAFT_linear.m'),fullfile(out,'run_wirephantom_SAFT_linear.m.txt'));
fprintf('Output folder %s\n',out);
offsets=(-c.roiHalfWidth:c.roiHalfWidth).'; ds=-c.roiHalfDepth:c.roiHalfDepth;
R=struct('options',opt,'frame',frames,'methods',methods,'labels',labels,'valid',valid, ...
    'z_mm',z,'sampleDepth_mm',(1:c.depthSamples)*c.dz_mm,'gainCF',gainCF,'gainPA',gainPA,...
    'geometry',geo,'gainGeo',gainGeo,'peak50',p,'kernel',kernel,'model',M,'cfg',c,'offsets',offsets,'ds',ds);
R.depth_mm=roi.CenterSample*c.dz_mm;
R.centerLine=roi.CenterLine; R.centerSample=roi.CenterSample;
R.clip=logical(roi.Clip69); R.crop=logical(roi.CroppedROI);
R.clean=~(R.clip | R.crop);
R.roi=nan(numel(offsets),numel(ds),n,nm,'single');
R.axial=nan(nv,n,nm,'single'); R.profile=nan(numel(offsets),n,nm);
R.gauss=R.profile; R.maxEnv=zeros(n,nm);
R.fixedAxial=R.axial;
storeRows=cell(n,nm);
fid=fopen(c.inputFile,'r','ieee-be'); assert(fid>=0);
finish=onCleanup(@()fclose(fid));
for k=1:n
    f=frames(k);
    assert(fseek(fid,(f-1)*c.lines*8192*2,'bof')==0);
    [u,num]=fread(fid,[8192 c.lines],'*uint16');
    assert(num==8192*c.lines);
    raw=double(u(1:c.depthSamples,:)).'/32768-1; clear u
    raw(:,1:200)=0; % same initial blanking as the archived workflow
    sample=roi.CenterSample(k); line=roi.CenterLine(k);
    check=raw(mod(line-1+(-34:34),c.lines)+1,sample+(-c.RFHalfWindow:c.RFHalfWindow));
    hit=any(check==-1 | check==32767/32768,'all');
    assert(hit==R.clip(k),'Unexpected clipping flag for frame %d.',f);
    [band,xa,xb]=invertEachLine(raw,M);
    env=zeros(c.lines,nv,nm,'single');
    for j=1:nm
        rf=zeros(c.lines,c.depthSamples);
        switch j
            case 1
                rf(:,valid)=raw(:,valid); g=gainPA;
            case 2
                rf(:,valid)=saftCF(raw,geo,valid); g=gainGeo;
            otherwise
                if j==3, x=raw;
                elseif j==4, x=band;
                elseif j==5, x=xa;
                else, x=xb;
                end
                rf(:,valid)=saftCF(x,p,valid); g=gainCF;
        end
        y=conv2(rf,kernel(:).','same');
        full=abs(hilbert(y.')).';
        e=full(:,valid).*g; % signed RF -> Hilbert -> depth gain, no scaling
        assert(all(isfinite(e),'all') && max(e,[],'all')>0);
        env(:,:,j)=single(e);
        R.maxEnv(k,j)=max(e,[],'all');
        [r,patch,pr,curve,tr]=measureAxialWire(e,k,j,R);
        R.roi(:,:,k,j)=single(patch); R.axial(:,k,j)=single(tr);
        R.profile(:,k,j)=pr; R.gauss(:,k,j)=curve;
        storeRows{k,j}=r;
    end
    % Hold lateral position fixed so that shifting one line cannot mimic
    % axial sharpening. Pick the local maximum within the same depth ROI.
    refLine=storeRows{k,3}.PeakLine;
    cols=find(abs(valid-sample)<=c.roiHalfDepth);
    for j=1:nm
        y=double(env(refLine,:,j)).';
        [~,idx]=max(y(cols)); iz=cols(idx);
        R.fixedAxial(:,k,j)=single(y);
        storeRows{k,j}.FixedLine=refLine;
        storeRows{k,j}.FixedSample=valid(iz);
        storeRows{k,j}.FixedAxial_um=axialWidth(y,iz,c.dz_mm);
        storeRows{k,j}.FixedEdge=ismember(iz,cols([1 end]));
    end
    if opt.SaveEnvelopes
        frame=f;
        save(fullfile(out,'frames',sprintf('frame_%03d.mat',f)), ...
            'frame','methods','env','valid','z','-v7','-nocompression');
    end
    clear env x y rf raw e full band xa xb
    fprintf('%2d/%d  frame %3d  %5.2f mm   axial FWHM (um) %s\n', ...
        k,n,f,R.depth_mm(k),mat2str(cellfun(@(r)r.Axial_um,storeRows(k,:)),4));
end
clear finish
T=struct2table(vertcat(storeRows{:}));
R.globalPeak=max(R.maxEnv,[],'all');
R.measurements=T; R.summary=summarizeResults(T,methods,c.focalDepth_mm);
save(fullfile(out,'results.mat'),'R','-v7.3');
writetable(T,fullfile(out,'measurements.csv'));
writetable(R.summary,fullfile(out,'summary.csv'));
U=table(M.freq_MHz(:),M.H(M.bin).',M.W(M.bin).',M.regA(M.bin).',M.regB(M.bin).',...
    'VariableNames',{'MHz','Magnitude','Taper','GainA','GainB'});
writetable(U,fullfile(out,'frequency_response.csv'));
disp(R.summary(R.summary.Set=="Clean" & R.summary.Against=="Peak50", ...
    {'Method','N','Axial_um','Delta_Axial_um','Delta_FixedAxial_um','Lateral_um','SNR_dB','Contrast_dB'}));
plotAxialComparison(R,out,opt.RenderFrames);
fprintf('Saved %s\n',out);
end


function M=makeInverse(fs,n,lambda)
% Even real Fourier multipliers preserve the recorded phase. The dB slope
% is descriptive, not an independent calibration of the electronics.
f=min(0:n-1,n-(0:n-1))*(fs/1e6/n);
bin=find(f>=2 & f<=42 & (0:n-1)<=n/2);
H=zeros(size(f)); use=f>=2 & f<=42;
H(use)=10.^((-30/40)*(f(use)-2)/20);
W=zeros(size(f)); W(f>=5 & f<=36)=1;
lo=f>2 & f<5; hi=f>36 & f<42;
W(lo)=sin(pi*(f(lo)-2)/6).^2;
W(hi)=cos(pi*(f(hi)-36)/12).^2;
regA=W.*H./(H.^2+lambda(1)); regB=W.*H./(H.^2+lambda(2));
assert(max(abs(regA(2:end)-fliplr(regA(2:end))))<1e-12);
M=struct('freq_MHz',f(bin),'bin',bin,'H',H,'W',W,'regA',regA,'regB',regB,...
    'lambda',lambda,'fs_Hz',fs,'nfft',n,'slope_dB_MHz',-0.75,'edges_MHz',[2 5 36 42]);
end

function [b,x,d]=invertEachLine(raw,M)
% Batched one-dimensional FFT along fast time. No mixing between A-lines.
[nl,nt]=size(raw); assert(M.nfft>=2*nt);
b=zeros(size(raw)); x=b; d=b;
for a=1:100:nl
    rows=a:min(a+99,nl);
    Y=fft(raw(rows,:),M.nfft,2);
    v=ifft(Y.*M.W,[],2,'symmetric'); b(rows,:)=v(:,1:nt);
    v=ifft(Y.*M.regA,[],2,'symmetric'); x(rows,:)=v(:,1:nt);
    v=ifft(Y.*M.regB,[],2,'symmetric'); d(rows,:)=v(:,1:nt);
end
end

function weighted=saftCF(x,p,v)
% Reuse the existing time shifts once, with one-way PA delays in samples.
r=v(:)-p.Nsz; K=double(p.N_saft(r))-1; K=K(:);
s=x(:,v); power=s.^2;
lines=(0:size(x,1)-1).';
for k=1:max(K)
    use=find(K>=k);
    src=round(v(use).'+p.time_delay(r(use),k));
    assert(all(src>=1 & src<=size(x,2)));
    a=x(mod(lines-k,size(x,1))+1,src);
    b=x(mod(lines+k,size(x,1))+1,src);
    s(:,use)=s(:,use)+a+b;
    power(:,use)=power(:,use)+a.^2+b.^2;
end
N=(2*K+1).';
cf=s.^2./(N.*power); cf(power==0)=0;
weighted=(s./N).*cf;
end

function [r,patch,profile,curve,y]=measureAxialWire(e,k,j,R)
c=R.cfg; z=R.z_mm; v=R.valid;
sample=R.centerSample(k); center=R.centerLine(k);
offset=R.offsets;
lines=mod(center-1+offset,c.lines)+1;
b=c.BackgroundOffsets(1):c.BackgroundOffsets(2);
side=mod(center-1+[-fliplr(b) b],c.lines)+1;
wire=abs(v-sample)<=c.roiHalfDepth;
noise=e(side,abs(v-sample)<=c.BackgroundHalfDepth);
patch=nan(numel(offset),numel(R.ds)); patch(:,ismember(sample+R.ds,v))=e(lines,wire);
[profile,ix]=max(e(lines,wire),[],2);
[pk,li]=max(profile); cols=find(wire);
iz=cols(ix(li)); y=e(lines(li),:).';
pitch=(c.radius_mm+z(iz))*c.dTheta;
[model,gof,info]=fit(offset,profile/pk,'gauss1');
curve=pk*model(offset);
width=2*sqrt(log(2))*abs(model.c1);
ax=axialWidth(y,iz,c.dz_mm);
r=struct;
r.Frame=R.frame(k); r.Method=R.methods(j); r.Depth_mm=R.depth_mm(k);
r.Clipped=R.clip(k); r.Cropped=R.crop(k); r.Clean=R.clean(k);
r.PeakLine=lines(li); r.PeakSample=v(iz); r.PeakDepth_mm=z(iz); r.Peak=pk;
r.PeakOnEdge=ismember(li,[1,numel(lines)]) || ismember(iz,cols([1 end]));
r.Lateral_um=width*pitch*1000; r.Axial_um=ax;
r.WidthLines=width; r.UnderTwo=width<2; r.FitR2=gof.rsquare; r.Converged=info.exitflag>0;
r.SNR_dB=20*log10(pk/max(std(noise(:)),eps));
r.Contrast_dB=20*log10(pk/max(mean(noise(:)),eps));
r.LineSNR_dB=20*log10(pk/max(std(y(~wire)),eps));
r.LineContrast_dB=20*log10(pk/max(mean(y(~wire)),eps));
r.Tail_dB=10*log10(sum(y(abs(v-v(iz))>24 & abs(v-v(iz))<=48).^2)/sum(y(abs(v-v(iz))<=24).^2));
end

function ax=axialWidth(y,iz,dz)
% Closest half-amplitude crossings around peak on the linear PA envelope.
pk=y(iz);
a=find(y(1:iz)<pk/2,1,'last'); b=find(y(iz:end)<pk/2,1,'first')+iz-1;
ax=NaN;
if ~isempty(a) && ~isempty(b)
    left=a+(pk/2-y(a))/(y(a+1)-y(a));
    right=b-1+(y(b-1)-pk/2)/(y(b-1)-y(b));
    ax=(right-left)*dz*1000;
end
end

function U=summarizeResults(T,methods,focus)
U=table;
for group=["All","Clean","Clipped","PreClean","PostClean"]
    base=T(T.Method==methods(3),:);
    switch group
        case "Clean", keep=base.Clean;
        case "Clipped", keep=base.Clipped;
        case "PreClean", keep=base.Clean & base.Depth_mm<focus;
        case "PostClean", keep=base.Clean & base.Depth_mm>=focus;
        otherwise, keep=true(height(base),1);
    end
    if ~any(keep), continue; end
    for j=1:numel(methods)
        A=T(T.Method==methods(j),:);
        controls=3;
        if j>=5, controls=[3 4]; end
        for q=controls
            C=T(T.Method==methods(q),:); assert(isequal(C.Frame,A.Frame));
            r=struct('Set',group,'Method',methods(j),'Against',methods(q),'N',nnz(keep));
            for name=["Axial_um","FixedAxial_um","Lateral_um","SNR_dB","Contrast_dB","Tail_dB","LineSNR_dB","LineContrast_dB"]
                u=A.(name)(keep); v=C.(name)(keep);
                r.(name)=median(u,'omitnan');
                r.("Delta_"+name)=median(u-v,'omitnan');
            end
            r.NarrowerLateral=nnz(A.Lateral_um(keep)<C.Lateral_um(keep));
            r.NarrowerAxial=nnz(A.Axial_um(keep)<C.Axial_um(keep));
            r.NarrowerFixed=nnz(A.FixedAxial_um(keep)<C.FixedAxial_um(keep));
            r.SNRWins=nnz(A.SNR_dB(keep)>C.SNR_dB(keep));
            r.UnderTwo=nnz(A.UnderTwo(keep));
            r.FitFailures=nnz(~A.Converged(keep)); r.Edges=nnz(A.PeakOnEdge(keep));
            r.InvalidAxial=nnz(~isfinite(A.Axial_um(keep)));
            U=[U;struct2table(r)]; %#ok<AGROW>
        end
    end
end
end

function plotAxialComparison(R,out,renderFrames)
% All six images have the same absolute dB reference over the entire run.
% Only the 1D traces in the profile plot use individual peak scaling.
T=R.measurements; n=numel(R.frame); nm=numel(R.methods);
assert(isequal(T.Frame,repmat(R.frame,nm,1)));
width=reshape(T.Axial_um,n,nm);
fixed=reshape(T.FixedAxial_um,n,nm);
colors=[.40 .45 .51; .52 .32 .72; .02 .32 .62; .66 .49 .08; .91 .24 .10; .00 .56 .44];
% Representative depths selected in advance, with a fallback for subsets.
[~,pick]=ismember([290 260 100],R.frame); pick=pick(pick>0);
if isempty(pick)
    [~,order]=sort(R.depth_mm);
    pick=order(unique(round(linspace(1,n,min(3,n)))));
end
drawWirePanels(R,pick,width,fullfile(out,'wire_comparison.png'));
drawWireDepth(R,width,fixed,colors,out);
drawWireProfiles(R,fixed,colors,out);
if ~renderFrames, return; end
panelDir=fullfile(out,'reconstructions');
if ~isfolder(panelDir), mkdir(panelDir); end
imageDir=fullfile(out,'full_images');
if R.options.SaveEnvelopes && ~isfolder(imageDir), mkdir(imageDir); end
for k=1:n
    file=sprintf('frame_%03d',R.frame(k));
    drawWirePanels(R,k,width,fullfile(panelDir,[file '.png']));
    if R.options.SaveEnvelopes
        D=load(fullfile(out,'frames',[file '.mat']),'env','frame');
        assert(D.frame==R.frame(k));
        for j=1:nm
            % Native polar image. Rows increase in depth, columns in A-line.
            dr=R.cfg.displayRange_dB;
            db=20*log10(max(D.env(:,:,j).'/R.globalPeak,10^(-dr/20)));
            img=uint8(255*(1+db/dr));
            imwrite(img,fullfile(imageDir,sprintf('%s_%s.png',file,R.methods(j))));
        end
        clear D
    end
    fprintf('Saved six images for frame %d (%d/%d)\n',R.frame(k),k,n);
end
end

function drawWirePanels(R,pick,width,path)
% Use one calibrated center for all methods, with the horizontal scale
% converted to arc length at the wire. Leave cropped samples blank.
m=numel(pick); nm=numel(R.methods);
h=162+224*m;
fig=figure('Visible','off','Color','w','Position',[20 30 1590 h]);
done=onCleanup(@()close(fig));
colormap(fig,gray(256));
dr=R.cfg.displayRange_dB;
wireText(fig,[.012 1-46/h .975 40/h],'Wire phantom   |   Axial FWHM in \mum',17,'bold','left');
wireText(fig,[.012 1-76/h .98 32/h],sprintf([ ...
    'Common display range  -%d to 0 dB     /     Horizontal: lateral offset (mm)     /     ' ...
    'Vertical: depth offset (mm)     /     Columns 4-6 use Peak50-CF'],dr),11,'normal','left');
for j=1:nm
    x0=139+(j-1)*240;
    wireText(fig,[x0/1590 1-114/h 221/1590 31/h],char(R.labels(j)),12,'bold','center');
    for row=1:m
        k=pick(row); y0=h-(117+224*(row-1)+160);
        ax=axes(fig,'Units','pixels','Position',[x0 y0 221 160]);
        z=R.ds*R.cfg.dz_mm;
        x=R.offsets*(R.cfg.radius_mm+R.depth_mm(k))*R.cfg.dTheta;
        e=double(R.roi(:,:,k,j)).';
        db=20*log10(max(e/R.globalPeak,10^(-dr/20)));
        im=imagesc(ax,x,z,db,[-dr 0]); im.AlphaData=isfinite(e);
        set(ax,'XLim',[-1.5 1.5],'YLim',[-.35 .35],'YDir','reverse', ...
            'XTick',[-1 0 1],'YTick',[-.3 0 .3],'Color',[.88 .90 .93],...
            'Box','off','TickLength',[0 0],'FontSize',10,'XColor',[.25 .3 .35],'YColor',[.25 .3 .35]);
        if j>1, ax.YTickLabel={}; end
        if j==1
            flag=''; if R.clip(k), flag='Clipped'; elseif R.crop(k), flag='Cropped'; end
            wireText(fig,[0 (y0+86)/h 91/1590 31/h],sprintf('F%d',R.frame(k)),12,'bold','center');
            wireText(fig,[0 (y0+57)/h 91/1590 31/h],sprintf('%.2f mm',R.depth_mm(k)),10,'normal','center');
            wireText(fig,[0 (y0+28)/h 91/1590 29/h],flag,10,'normal','center');
        end
        wireText(fig,[x0/1590 (y0-55)/h 221/1590 30/h],sprintf('%.1f',width(k,j)),12,'bold','center');
    end
end
wireText(fig,[.012 1/h .98 33/h], ...
    'A and B denote regularized inversion. Bandpass only uses the same taper. All six use the final 5-20 MHz filter and depth gain.',10,'normal','left');
exportgraphics(fig,path,'Resolution',125,'BackgroundColor','white');
end

function wireText(fig,pos,str,sz,weight,align)
annotation(fig,'textbox',pos,'String',str,'Interpreter','tex','EdgeColor','none',...
    'FontName','Arial','FontSize',sz,'FontWeight',weight,'Color',[.09 .17 .25],...
    'HorizontalAlignment',align,'VerticalAlignment','middle','Margin',0);
end

function drawWireDepth(R,width,fixed,C,out)
T=R.measurements; n=numel(R.frame); nm=numel(R.methods);
[z,order]=sort(R.depth_mm); clean=R.clean(order);
edge=[min(z)-.5 max(z)+.5];
Y={width, fixed-fixed(:,3),reshape(T.SNR_dB,n,nm),reshape(T.Contrast_dB,n,nm)};
titles={'Axial FWHM at each peak','Fixed A-line change from Peak50-CF','Signal-to-noise ratio','Contrast'};
units={'FWHM (\mum)','FWHM difference (\mum)','SNR (dB)','Contrast (dB)'};
fig=figure('Visible','off','Color','w','Position',[10 10 1440 875]);
done=onCleanup(@()close(fig));
t=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(t,'Six reconstructions across wire depth','FontSize',18);
subtitle(t,sprintf('%d of %d frames have unclipped RF and a complete ROI.   Faint crosses mark excluded frames.   Vertical line marks focus.',nnz(clean),n),'FontSize',12);
for q=1:4
    ax=nexttile(t); hold(ax,'on'); grid(ax,'on'); box(ax,'off');
    vals=Y{q}(order,:); pens=gobjects(1,nm);
    use=1:nm;
    if q==2
        use=4:6;
        yline(ax,0,'-','Color',C(3,:),'LineWidth',1.4);
    end
    if R.cfg.focalDepth_mm>=edge(1) && R.cfg.focalDepth_mm<=edge(2)
        xline(ax,R.cfg.focalDepth_mm,'--','Color',[.50 .55 .60]);
    end
    for j=use
        y=vals(:,j);
        plot(ax,z(~clean),y(~clean),'x','Color',C(j,:)*.47+.53,'MarkerSize',7,'LineWidth',1.2);
        y(~clean)=NaN;
        pens(j)=plot(ax,z,y,'-o','Color',C(j,:),'LineWidth',1.7,'MarkerSize',5,'MarkerFaceColor',C(j,:));
    end
    set(ax,'XLim',edge,'FontSize',11,'GridAlpha',.13);
    xlabel(ax,'Wire depth (mm)'); ylabel(ax,units{q});
    title(ax,titles{q},'FontSize',13);
    if q==1
        lg=legend(ax,pens,R.labels,'Orientation','horizontal','Box','off','FontSize',11);
        lg.Layout.Tile='south';
    end
end
exportgraphics(fig,fullfile(out,'metrics_by_depth.png'),'Resolution',130);
end

function drawWireProfiles(R,fixed,C,out)
% Same A-line and same depth origin (Peak50 maximum). Display relative
% amplitudes to inspect widths independent of the spectral gain.
n=numel(R.frame); nm=numel(R.methods);
sample=reshape(R.measurements.FixedSample,n,nm);
ids=find(R.clean);
if isempty(ids), ids=1:n; end
pick=[];
for requested=[9.45 17.66]
    [~,q]=min(abs(R.depth_mm(ids)-requested));
    pick(end+1)=ids(q); %#ok<AGROW>
end
pick=unique(pick,'stable');
fig=figure('Visible','off','Color','w','Position',[10 10 1330 540]);
done=onCleanup(@()close(fig));
t=tiledlayout(fig,1,numel(pick),'TileSpacing','compact','Padding','compact');
title(t,'Axial profiles on the same A-line','FontSize',18);
subtitle(t,'Peak-scaled linear envelopes for width comparison.   The dotted line marks half amplitude.   Widths are in \mum.','FontSize',12);
for k=pick
    ax=nexttile(t); hold(ax,'on'); grid(ax,'on');
    yline(ax,.5,':','Color',[.18 .22 .27],'LineWidth',1.5);
    x=(R.valid-sample(k,3))*R.cfg.dz_mm*1000;
    pens=gobjects(1,nm);
    for j=1:nm
        y=double(R.fixedAxial(:,k,j));
        y=y/y(R.valid==sample(k,j));
        pens(j)=plot(ax,x,y,'Color',C(j,:),'LineWidth',1.8);
        if j==6, pens(j).LineStyle='--'; end
    end
    set(ax,'XLim',[-235 335],'YLim',[0 1.09],'FontSize',11,'GridAlpha',.12);
    xlabel(ax,'Depth from Peak50-CF peak (\mum)'); ylabel(ax,'Relative envelope');
    title(ax,sprintf('Frame %d   /   %.2f mm   /   A-line %d',R.frame(k),R.depth_mm(k),R.measurements.FixedLine(k)));
    legend(ax,pens,R.labels+"   "+compose('%.1f',fixed(k,:)), ...
        'Location','northeast','Box','off','FontSize',9);
end
exportgraphics(fig,fullfile(out,'axial_profiles.png'),'Resolution',130);
end
