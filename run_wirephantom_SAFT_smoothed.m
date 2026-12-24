function [results,runDir] = run_wirephantom_SAFT_smoothed(options)
% Compare the archived 1.5x geometric SAFT and SAFT-CF to a symmetric RF
% delay calibration derived from the same wire sweep. All shifts in samples.
% [results,runDir] = run_wirephantom_SAFT_smoothed;
% run_wirephantom_SAFT_smoothed(Frames=[50 160 250 297],SaveEnvelopes=false)
% run_wirephantom_SAFT_smoothed(PlotRun=runDir) regenerates the figures.
% Frames restricts reconstruction only. Calibration uses all reference depths.
% Bandwidth_mm=0 selects the half-width by leaving out each distinct depth.
% The existing reference run, RF data, ReadFilePAUS and PA_snr_contrast are required.
% In delay_data.mat, center is column 35. smoothedDelay is fractional.
% appliedDelay is the integer lookup, with NaNs outside each active aperture.
% pSmooth.time_delay is already calibrated and ready for PA_SAFT.
% The same wire data provide calibration and performance measurements.
arguments
    options.ReferenceDir (1,1) string = ""
    options.Frames (1,:) double {mustBePositive,mustBeInteger} = 50:300
    options.Bandwidth_mm (1,1) double {mustBeFinite,mustBeNonnegative} = 0
    options.SaveEnvelopes (1,1) logical = true
    options.PlotRun (1,1) string = ""
end
here = fileparts(mfilename('fullpath'));
if strlength(options.PlotRun)>0
    runDir = char(options.PlotRun);
    S = load(fullfile(runDir,'results.mat'),'results');
    results = S.results;
    makeFigures(results,runDir);
    return
end
ref = char(options.ReferenceDir);
if isempty(ref)
    ref = fullfile(here,'wire_phantom_linear','20261223_183549_301_251frames_delay1.5_cap18');
end
S = load(fullfile(ref,'settings.mat'),'cfg','p','kernel');
A = load(fullfile(ref,'depth_data.mat'),'depthData');
d = A.depthData;
cfg = S.cfg;
pCurrent = S.p;                     % already scaled. Never multiply again
kernel = S.kernel;
cfg.referenceDir = ref;
cfg.Frames = options.Frames;
cfg.SaveEnvelopes = options.SaveEnvelopes;
cfg.methodNames = ["SAFT","SAFT_CF","Smoothed_SAFT","Smoothed_SAFT_CF"];
cfg.beamformer = 'symmetricSAFT';
cfg.bandwidthCandidates_mm = [0.35 0.5 0.75 1 1.25 1.5];
if options.Bandwidth_mm>0, cfg.bandwidthCandidates_mm = options.Bandwidth_mm; end
cfg.minLocalDepths = 9;
cfg.sparseCutoff = 5;
cfg.constantEdge_mm = 0.15;
cfg.taper_mm = 0.30;
cfg.matlabVersion = version;
assert(numel(unique(cfg.Frames))==numel(cfg.Frames) && ~isempty(cfg.Frames));
[found,idx] = ismember(cfg.Frames,d.frame);
assert(all(found),'Each requested frame needs a baseline in the reference batch.');
assert(isequal(d.offsets,-34:34) && all(d.N_saft<=35),'Expected a 69-line reference window.');
assert(isequal(isfinite(d.idealShift_samples),d.inAperture) && ...
    isequal(d.inAperture,fliplr(d.inAperture)) && all(d.idealShift_samples(:,35)==0));
assert(strcmpi(which('PA_snr_contrast'),fullfile(here,'PA_snr_contrast.m')), ...
    'Run from Taylor_SAFT to use the same measurement helper.');
if isempty(which('ReadFilePAUS')) && isfile(cfg.reader)
    oldPath = path;
    cleaner = onCleanup(@()path(oldPath));
    addpath(fileparts(cfg.reader));
end
assert(strcmpi(which('ReadFilePAUS'),cfg.reader),'Check the path to the original ReadFilePAUS reader.');
source = dir(cfg.inputFile);
assert(isscalar(source) && source.bytes==cfg.inputBytes,'Missing or changed RF file.');
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
runDir = fullfile(here,'wire_phantom_linear',sprintf('smoothed_%s_%dframes',stamp,numel(cfg.Frames)));
[ok,msg,id] = mkdir(runDir);
assert(ok && isempty(id),'Cannot create a new run folder. %s',msg);
mkdir(fullfile(runDir,'frames'));
if cfg.SaveEnvelopes, mkdir(fullfile(runDir,'envelopes')); end
copyfile([mfilename('fullpath') '.m'],fullfile(runDir,'run_wirephantom_SAFT_smoothed.m.txt'));
fprintf('Output folder: %s\n',runDir);

[pSmooth,delays,diagnostics,cv] = calibrate(d,pCurrent,cfg);
cfg.bandwidth_mm = delays.bandwidth_mm;
disp(cv);
fprintf('Selected half-width %.2f mm. %d of %d pair observations flagged.\n', ...
    cfg.bandwidth_mm,nnz(diagnostics.Outlier),height(diagnostics));
save(fullfile(runDir,'delay_data.mat'),'-struct','delays','-v7');
save(fullfile(runDir,'delay_data.mat'),'pCurrent','pSmooth','kernel','cfg','-append');
writetable(diagnostics,fullfile(runDir,'delay_pairs.csv'));
writetable(cv,fullfile(runDir,'bandwidth_check.csv'));

% The two controls are the original double-precision measurements from the
% reference run. Reconstruct the smoothed branches from the same raw file.
n = numel(cfg.Frames);
metrics = cell(n,4);
for k = 1:n
    frame = cfg.Frames(k);
    t = tic;
    base = load(fullfile(ref,'frames',sprintf('frame_%03d.mat',frame)), ...
        'frameMetrics','frameProfiles');
    for m = 1:2
        metrics{k,m} = base.frameMetrics(m+1);
        metrics{k,m}.Method = string(metrics{k,m}.Method);
        assert(metrics{k,m}.Method==cfg.methodNames(m) && metrics{k,m}.Frame==frame);
    end
    assert(metrics{k,2}.PeakLine==d.centerLine(idx(k)) && ...
        metrics{k,2}.PeakSample==d.centerSample(idx(k)),'Reference frame differs from calibration.');
    wire = base.frameProfiles{1};
    side = sideRegions(base.frameMetrics(1).PeakLine,base.frameMetrics(1).PeakSample,cfg);
    acquisition = ReadFilePAUS(char(cfg.DataFolder),frame,cfg.fileID);
    rf = acquisition{1}(1:cfg.depthSamples,:).';
    clear acquisition
    rf(:,1:200) = 0;
    [plain,weighted,normalization] = symmetricSAFT(rf,pSmooth);
    clear rf
    env = {linearEnvelope(plain,kernel),linearEnvelope(weighted,kernel)};
    clear plain weighted
    frameProfiles = base.frameProfiles(2:3);
    [u,v] = meshgrid(wire.detailAxis_mm);
    R = cfg.radius_mm+side.referenceSample*cfg.dz_mm;
    a = mod(side.referenceLine-1+atan2(u,R+v)/cfg.dTheta,cfg.lines)+1;
    z = (hypot(u,R+v)-cfg.radius_mm)/cfg.dz_mm;
    for m = 1:2
        [metrics{k,m+2},q] = measureWire(env{m},wire.lines,wire.samples,wire.offsets, ...
            frame,cfg.methodNames(m+2),cfg,side);
        q.detail = single(interp2([env{m};env{m}(1,:)],z,a,'linear',0));
        q.detailAxis_mm = wire.detailAxis_mm;
        frameProfiles{m+2} = q;
        assert(isequal(q.background2D.left,wire.background2D.left) && ...
            isequal(q.background2D.right,wire.background2D.right) && ...
            isequal(q.background2D.samples,wire.background2D.samples));
    end
    frameMetrics = [metrics{k,:}];
    for m = 1:4, frameMetrics(m).Method = char(frameMetrics(m).Method); end
    save(fullfile(runDir,'frames',sprintf('frame_%03d.mat',frame)), ...
        'frame','frameMetrics','frameProfiles','normalization','-v6');
    if cfg.SaveEnvelopes
        envSmoothedSAFT = single(env{1});
        envSmoothedSAFTCF = single(env{2});
        save(fullfile(runDir,'envelopes',sprintf('linear_%s_%03d.mat',cfg.fileID,frame)), ...
            'frame','envSmoothedSAFT','envSmoothedSAFTCF','normalization','-v6');
        clear envSmoothedSAFT envSmoothedSAFTCF
    end
    clear env
    fprintf('Frame %d (%d/%d), depth %.3f mm, SAFT-CF FWHM %.3f to %.3f mm (%.1f s)\n', ...
        frame,k,n,d.depth_mm(idx(k)),metrics{k,2}.FWHM_mm,metrics{k,4}.FWHM_mm,toc(t));
end
measurements = struct2table(vertcat(metrics{:}));
[comparison,summary] = pairedResults(measurements,cfg,d.depth_mm(idx(:)));
measurements = sortrows(measurements,{'Frame','Method'});
writetable(measurements,fullfile(runDir,'measurements.csv'));
writetable(comparison,fullfile(runDir,'comparison_by_depth.csv'));
writetable(summary,fullfile(runDir,'summary.csv'));
results = struct('settings',cfg,'delays',delays,'diagnostics',diagnostics, ...
    'bandwidthCheck',cv,'measurements',measurements,'comparison',comparison,'summary',summary);
save(fullfile(runDir,'results.mat'),'results','-v7');
disp(summary);
makeFigures(results,runDir);
fprintf('Finished %d frames. Saved in %s\n',n,runDir);
end

function [pSmooth,D,T,cv] = calibrate(d,p,cfg)
% A delay is a signed RF lookup shift. Average values without changing the
% sign on either side. Only active pairs are valid calibration samples.
I = d.idealShift_samples;
P = (I+fliplr(I))/2;
P(:,35) = 0;
maxOffset = max(p.N_saft)-1;
widths = cfg.bandwidthCandidates_mm;
z = d.depth_mm(:);
gridSample = (p.Nsz+1:p.Nez)';
gridDepth = gridSample*cfg.dz_mm;
B = cell(2,maxOffset);
allError = [];
for k = 1:maxOffset
    for branch = 1:2
        r = find(isfinite(P(:,35+k)) & ((z>cfg.focalDepth_mm)==(branch==2)));
        if isempty(r), continue; end
        % Equal weight per unique depth. Never split a repeated depth
        % between the training set and the held-out observation.
        [x,~,g] = unique(z(r));
        y = accumarray(g,P(r,35+k),[],@median);
        n = numel(x);
        err = nan(n,numel(widths));
        for i = 1:n
            use = (1:n)'~=i;
            if n<2, continue; end
            for w = 1:numel(widths)
                pred = localFit(x(use),y(use),x(i),widths(w),cfg);
                err(i,w) = abs(y(i)-pred);
            end
        end
        B{branch,k} = struct('x',x,'y',y,'obs',r,'group',g);
        allError = [allError;err]; %#ok<AGROW>
    end
end
cv = table(widths(:),mean(allError,1,'omitnan').',median(allError,1,'omitnan').', ...
    sum(isfinite(allError),1).','VariableNames',{'HalfWidth_mm','MeanAbsError_samples', ...
    'MedianAbsError_samples','HeldOutDepthOffsetCount'});
[~,best] = min(cv.MeanAbsError_samples);
h = widths(best);
cv.Selected = (1:height(cv))'==best;
pSmooth = p;
parts = cell(size(B));
coeff = zeros(numel(gridSample),maxOffset);
for k = 1:maxOffset
    for branch = 1:2
        b = B{branch,k};
        if isempty(b), continue; end % no depth support, keep geometry
        x = b.x; y = b.y;
        fit = zeros(size(x)); scale = zeros(size(x));
        for i = 1:numel(x)
            [fit(i),scale(i)] = localFit(x,y,x(i),h,cfg);
        end
        rows = p.N_saft(:)>k & ((gridDepth>cfg.focalDepth_mm)==(branch==2));
        q = gridDepth(rows);
        clamped = min(max(q,x(1)),x(end));
        if numel(x)==1
            fitted = repmat(fit,size(q));
        else
            fitted = interp1(x,fit,clamped,'linear');
        end
        % Avoid a step at the edge of the calibration. Hold the nearest
        % fit for 0.15 mm, then taper its contribution to zero over 0.30 mm.
        weight = max(0,min(1,1-(abs(q-clamped)-cfg.constantEdge_mm)/cfg.taper_mm));
        coeff(rows,k) = weight;
        pSmooth.time_delay(rows,k) = weight.*fitted+(1-weight).*p.time_delay(rows,k);
        r = b.obs;
        pred = fit(b.group);
        residual = P(r,35+k)-pred;
        sigma = scale(b.group);
        parts{branch,k} = table(d.frame(r),z(r),repmat(k,numel(r),1),I(r,35-k),I(r,35+k), ...
            P(r,35+k),pred,residual,abs(residual)>4.685*sigma, ...
            'VariableNames',{'Frame','Depth_mm','AbsOffset','Left_samples','Right_samples', ...
            'Paired_samples','Smoothed_samples','Residual_samples','Outlier'});
    end
end
T = sortrows(vertcat(parts{~cellfun(@isempty,parts)}),{'Depth_mm','Frame','AbsOffset'});
active = (1:maxOffset)<p.N_saft(:);
lookup = round(gridSample+pSmooth.time_delay(:,1:maxOffset));
assert(all(lookup(active)>200 & lookup(active)<=cfg.depthSamples),'Invalid smoothed RF index.');
% Save continuous estimates separately from the integer lookups. Only
% round the source position, identically to the original PA_SAFT.
S = nan(size(I)); S(:,35) = 0;
C = S;
for k = 1:maxOffset
    use = d.inAperture(:,35+k);
    rows = d.centerSample(use)-p.Nsz;
    S(use,[35-k 35+k]) = repmat(pSmooth.time_delay(rows,k),1,2);
    C(use,[35-k 35+k]) = repmat(p.time_delay(rows,k),1,2);
end
applied = round(d.centerSample+S)-d.centerSample;
assert(isequaln(round(d.centerSample+C)-d.centerSample,d.currentShift_samples));
assert(isequaln(S,fliplr(S)) && all(S(:,35)==0) && isequal(isfinite(S),d.inAperture));
D = struct('frameNumbers',d.frame,'depth_mm',z,'offsets',d.offsets,'centerSample',d.centerSample, ...
    'currentDelay',d.currentShift_samples,'idealDelay',I,'pairedDelay',P,'smoothedDelay',S, ...
    'appliedDelay',applied,'samplesToNs',1e9/cfg.fs_Hz,'bandwidth_mm',h, ...
    'gridSample',gridSample,'gridDepth_mm',gridDepth,'smoothWeight',coeff);
end

function [estimate,s] = localFit(x,y,x0,h,cfg)
% Local linear fit for irregular depths. Robust initial slope from the
% median pairwise slope, then Tukey bisquare residual weights. A half-sample
% noise floor keeps small quantization differences from dominating the fit.
n = numel(x);
if n<=cfg.sparseCutoff
    estimate = median(y);
    s = max(.5,1.4826*median(abs(y-estimate)));
    return
end
dist = abs(x-x0);
ordered = sort(dist);
h = max(h,1.2*ordered(min(n,cfg.minLocalDepths)));
use = dist<h;
u = x(use)-x0; v = y(use);
w0 = (1-(u/h).^2).^2;
du = u-u.';
dv = v-v.';
keep = du>0;
slope = median(dv(keep)./du(keep));
estimate = median(v-slope*u);
for iteration = 1:3
    residual = v-estimate-slope*u;
    s = max(.5,1.4826*median(abs(residual-median(residual))));
    w = w0.*max(0,1-(residual/(4.685*s)).^2).^2;
    mass = sum(w);
    if mass<=eps, break; end
    xbar = sum(w.*u)/mass;
    ybar = sum(w.*v)/mass;
    variance = sum(w.*(u-xbar).^2);
    if variance<=eps, break; end
    slope = sum(w.*(u-xbar).*(v-ybar))/variance;
    estimate = ybar-slope*xbar;
end
end

function [T,summary] = pairedResults(M,cfg,depth)
n = numel(cfg.Frames);
T = table(cfg.Frames(:),depth(:),'VariableNames',{'Frame','SAFT_CF_Depth_mm'});
for m = 1:4
    rows = (m-1)*n+(1:n);
    name = cfg.methodNames(m)+"_";
    for field = ["FWHM_mm","SNR2D_dB","Contrast2D_dB","FWHM_lines","BelowTwoIntervals","FitR2"]
        T.(name+field) = M.(field)(rows);
    end
end
a = cell(2,3);
fields = ["FWHM_mm","SNR2D_dB","Contrast2D_dB"];
for m = 1:2
    base = cfg.methodNames(m);
    test = cfg.methodNames(m+2);
    T.(test+"_WidthReduction_pct") = 100*(1-T.(test+"_FWHM_mm")./T.(base+"_FWHM_mm"));
    for k = 1:3
        v = T.(base+"_"+fields(k));
        w = T.(test+"_"+fields(k));
        T.(test+"_Change_"+fields(k)) = w-v;
        improved = (w>v);
        if k==1, improved = (w<v); end
        a{m,k} = table(base,fields(k),n,median(v),median(w),median(w-v),nnz(improved), ...
            'VariableNames',{'Method','Metric','Frames','CurrentMedian','SmoothedMedian', ...
            'MedianPairedChange','FramesImproved'});
    end
end
summary = vertcat(a{:});
T = sortrows(T,{'SAFT_CF_Depth_mm','Frame'});
end

function [saft,weighted,normalization] = symmetricSAFT(raw,p)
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
nf = 2*double(p.N_saft(:)).'-1;
cf = abs(saft(:,z)).^2./(energy(:,z).*nf);
cf(isnan(cf)) = 0;
saft(:,z) = saft(:,z)./nf;
weighted = raw;
weighted(:,z) = saft(:,z).*cf;
% Match the helper's compensation and normalization before depth gating.
scale = reshape(p.amp_norm,1,[]);
saft(:,z) = saft(:,z)./scale;
weighted(:,z) = weighted(:,z)./scale;
normalization = [max(abs(saft(:))) max(abs(weighted(:)))];
saft = saft/normalization(1);
weighted = weighted/normalization(2);
outside = [1:p.Nsz p.Nez:size(raw,2)];
saft(:,outside) = 0;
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

function makeFigures(R,runDir)
cfg = R.settings;
D = R.delays;
x = D.offsets;
[z,~,group] = unique(D.depth_mm);
edges = [z(1)-(z(2)-z(1))/2; (z(2:end)+z(1:end-1))/2; z(end)+(z(end)-z(end-1))/2];
cols = any(isfinite(D.idealDelay),1);
maps = {D.currentDelay,D.idealDelay,D.pairedDelay,D.smoothedDelay};
names = {'Current geometric','Measured ideal','Opposite sides averaged','Robust depth fit'};
lim = max(abs([D.currentDelay(:);D.idealDelay(:);D.smoothedDelay(:)]),[],'omitnan');
fig = figure('Name','Delay calibration','Color','w','Position',[40 70 1520 765]);
layout = tiledlayout(fig,1,4,'TileSpacing','compact','Padding','compact');
title(layout,{'RF delay calibration across the wire sweep', ...
    'Blank cells lie outside the active aperture. Equal depths are averaged for display only.'});
colormap(fig,interp1([0 .5 1],[.04 .24 .57;.995 .98 .92;.73 .10 .04],linspace(0,1,257)));
for j = 1:4
    ax = nexttile(layout);
    depthCells(ax,x(cols),edges,group,maps{j}(:,cols));
    ax.Color = [.90 .92 .94];
    ax.CLim = [-lim lim];
    yline(ax,cfg.focalDepth_mm,'k:','15 mm','LabelHorizontalAlignment','left');
    title(ax,names{j});
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'RF lookup shift (samples)';
xlabel(layout,'A-line offset from the current SAFT-CF peak');
ylabel(layout,'Acoustic depth (mm)');
exportgraphics(fig,fullfile(runDir,'delay_maps.png'),'Resolution',160);

T = R.diagnostics;
fig = figure('Name','Smoothed delay profiles','Color','w','Position',[40 60 1490 785]);
layout = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
title(layout,sprintf('Signed delay versus depth   |   Robust local linear fits   |   %.2f mm nominal half-width',D.bandwidth_mm));
for off = [1 2 4 8 12 18]
    ax = nexttile(layout); hold(ax,'on');
    A = T(T.AbsOffset==off,:);
    [~,idx] = ismember(A.Frame,D.frameNumbers);
    h1 = plot(ax,A.Depth_mm,A.Paired_samples,'.','MarkerSize',10,'Color',[.43 .60 .72]);
    for branch = [false true]
        use = (A.Depth_mm>cfg.focalDepth_mm)==branch;
        if ~any(use), continue; end
        h2 = plot(ax,A.Depth_mm(use),D.currentDelay(idx(use),35+off),'--','LineWidth',1.25,'Color',[.16 .24 .36]);
        h3 = plot(ax,A.Depth_mm(use),A.Smoothed_samples(use),'-','Color',[.88 .28 .04],'LineWidth',2);
    end
    h4 = plot(ax,[NaN;A.Depth_mm(A.Outlier)],[NaN;A.Paired_samples(A.Outlier)],'o','Color',[.7 .1 .21],'MarkerSize',8,'LineWidth',1.5);
    span = max(A.Depth_mm)-min(A.Depth_mm);
    xlim(ax,[min(A.Depth_mm) max(A.Depth_mm)]+[-1 1]*max(.03*span,.05));
    if min(A.Depth_mm)<cfg.focalDepth_mm && max(A.Depth_mm)>cfg.focalDepth_mm
        xline(ax,cfg.focalDepth_mm,':','Color',[.38 .42 .45]);
    end
    title(ax,sprintf('Offset +/- %d   |   %d pairs',off,height(A)));
    grid(ax,'on'); ax.GridAlpha = .13; ax.FontSize = 11;
    if off==1
        lg = legend(ax,[h1 h2 h3 h4],{'Pair mean','Current lookup','Smoothed delay','Flagged pair'}, ...
            'Orientation','horizontal','Box','off');
        lg.Layout.Tile = 'north';
    end
end
xlabel(layout,'Acoustic depth (mm)');
ylabel(layout,'RF lookup shift (samples)');
exportgraphics(fig,fullfile(runDir,'delay_profiles.png'),'Resolution',160);

plotPerformance(R.comparison,cfg,runDir);
% Representative paired images use the same coordinates at each depth.
T = R.comparison;
[~,focus] = min(abs(T.SAFT_CF_Depth_mm-cfg.focalDepth_mm));
examples = unique([1 focus height(T)],'stable');
fig = figure('Name','Wire comparison','Color','w','Position',[45 40 1430 970]);
layout = tiledlayout(fig,numel(examples),4,'TileSpacing','compact','Padding','compact');
title(layout,'Wire reconstructions   |   Each image is relative to its own peak');
names = ["Current SAFT","Smoothed SAFT","Current SAFT-CF","Smoothed SAFT-CF"];
order = [1 3 2 4];
for i = examples
    F = load(fullfile(runDir,'frames',sprintf('frame_%03d.mat',T.Frame(i))),'frameProfiles','frameMetrics');
    for m = 1:4
        ax = nexttile(layout);
        q = F.frameProfiles{order(m)};
        img = double(q.detail);
        imagesc(ax,q.detailAxis_mm,q.detailAxis_mm,20*log10(max(img/max(img(:)),eps)),[-cfg.displayRange_dB 0]);
        axis(ax,'image','xy');
        title(ax,sprintf('%s   |   %.3f mm',names(m),F.frameMetrics(order(m)).FWHM_mm));
        if m==1, ylabel(ax,sprintf('#%d   |   %.2f mm',T.Frame(i),T.SAFT_CF_Depth_mm(i))); end
    end
end
colormap(fig,hot(256)); cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'Relative amplitude (dB)';
xlabel(layout,'Tangential offset (mm)   |   Titles give the fitted lateral FWHM');
ylabel(layout,'Radial offset (mm)');
exportgraphics(fig,fullfile(runDir,'wire_comparison.png'),'Resolution',160);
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

function plotPerformance(T,cfg,runDir)
% Every fit appears at the same pre-calibration reference depth across
% methods. Dots are individual frames. Lines are 0.25 mm bin medians.
depth = T.SAFT_CF_Depth_mm;
[~,~,bin] = unique(floor(depth/0.25));
mid = accumarray(bin,depth,[],@median);
fig = figure('Name','Current versus smoothed delays','Color','w','Position',[40 40 1380 990]);
layout = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
title(layout,{sprintf('Current versus smoothed delays   |   %d frames   |   Matched 2D background regions',height(T)),...
    'Points show individual frames. Lines show medians in 0.25 mm depth bins. Open circles mark fits below two A-line intervals.'});
names = ["SAFT","SAFT-CF"];
methods = ["SAFT","Smoothed_SAFT"; "SAFT_CF","Smoothed_SAFT_CF"];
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
            lg = legend(ax,lines,{'Current delays','Smoothed delays'},'Orientation','horizontal','Box','off');
            lg.Layout.Tile = 'north';
        end
    end
end
xlabel(layout,'Acoustic depth of the current SAFT-CF peak (mm)');
exportgraphics(fig,fullfile(runDir,'performance_smoothed.png'),'Resolution',170);
end
