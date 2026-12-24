% PA imaging of Sitai's elastography acquisition. Run this script from Taylor_SAFT.
% The default archive label is 1200. In the 21-frame extract, local frame 1
% matches every RF sample stored in elastography/1200/raw_PA_signal.fig.
% Set requestedFrame to a local index (1:21) to inspect another frame.
% The demo branch preserves the original aperture and 1.5x geometry.
% A second geometric control matches the aperture of the wire calibration.
% All branches receive the same unprocessed input after the original crop.
% The five aperture presets and RefitOnly come from the all-depth 251-frame
% wire calibration. Their signed lookup tables already include the final delays.
% aperture_results.mat saves common-scale RF and linear envelopes as
% [A-line x sample x method]. Use methodNames to select each third index.
% The original three-control outputs are retained separately for continuity.
ParentFolder = fileparts(mfilename('fullpath'));
requestedFrame = 1200;
% Only the PA binary lives in the experiment folder. Keep the archived
% frame references, calibrations and comparison outputs beside this script.
dataFolder = 'C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20261224_elastography';
filename = '013941';
delay_multiplier = 1.5;
normalization = 1;          % original post-log depth normalization
rp = 6.2;                   % rotation radius (mm)
vs = 1500;                  % m/s
fs = 180e6;                 % Hz
dr = vs*1e3/fs;             % one-way acoustic distance in mm per sample
calibrationFile = fullfile(ParentFolder,'wire_phantom_linear', ...
    'smoothed_20261224_130927_666_251frames','delay_data.mat');
archiveRoot = fullfile(ParentFolder,'elastography');
comparisonRoot = fullfile(archiveRoot,'aperture_comparison');
apertureFolder = fullfile(comparisonRoot,'calibration_251');
methodNames = {'Current','Matched','Smoothed','RefitOnly','Peak50','Peak25','Energy95','Stable','Split'};
zoomX = [-2 4];             % same detail as the archived frame 1200 examples
zoomY = [14 20];
assert(strcmpi(which('PA_SAFT'),fullfile(ParentFolder,'PA_SAFT.m')) && ...
    strcmpi(which('PA_saft_pipeline'),fullfile(ParentFolder,'PA_saft_pipeline.m')), ...
    'Run from Taylor_SAFT to use the local SAFT helpers.');
assert(~isempty(which('log_compress')),'Add the PA_reconstruction folder to the MATLAB path.');

%% Load the original pipeline and the already fitted wire delays
S = load(fullfile(ParentFolder,'SAFT_param.mat'),'SAFT_param');
SAFT_param = S.SAFT_param;
SAFT_param.time_delay = SAFT_param.time_delay * delay_multiplier;
F = load(fullfile(ParentFolder,'PA_filter.mat'),'filter');
filter = F.filter;
filter.db = 45;
cal = load(calibrationFile,'pSmooth','pCurrent','cfg','depth_mm','smoothWeight');
assert(cal.cfg.fs_Hz==fs && cal.cfg.soundSpeed_m_s==vs && ...
    cal.cfg.lines==1000 && cal.cfg.depthSamples==2500 && cal.cfg.radius_mm==rp && ...
    cal.cfg.focalDepth_mm==15 && abs(cal.pSmooth.dr-dr)<1e-12, ...
    'The wire calibration and acquisition geometry differ.');
SAFT_param_matched = SAFT_param;
addedPair = SAFT_param.N_saft(:)==1;
SAFT_param_matched.N_saft(addedPair) = 2;
SAFT_param_matched.time_delay(addedPair,1) = 0;
assert(isequaln(SAFT_param_matched,cal.pCurrent), ...
    'Current geometry, multiplier or compensation differs from the wire baseline.');
SAFT_param_smooth = cal.pSmooth;  % no further delay multiplier
same = SAFT_param_smooth;
same.time_delay = SAFT_param_matched.time_delay;
assert(isequaln(same,SAFT_param_matched),'Matched and smoothed branches must differ only in delays.');
methodParams = loadApertures(apertureFolder,methodNames,SAFT_param,SAFT_param_matched, ...
    SAFT_param_smooth,cal.cfg.depthSamples);
valid = (SAFT_param.Nsz+1):(SAFT_param.Nez-1);
[PA_input,filenumber,sourceInfo] = readElastography( ...
    dataFolder,archiveRoot,filename,requestedFrame,valid);
fprintf('PA input: %s\n',sourceInfo.file);
N_ascan = size(PA_input,1);
z = dr*(1:size(PA_input,2));
da = 2*pi/N_ascan;
r1 = rp+z;
assert(all(isfinite(PA_input(:))) && any(PA_input(:)~=0),'Invalid PA frame.');
sourceInfo.adcLimitSamples = nnz(PA_input(:,valid)<=-1 | PA_input(:,valid)>=1-1/32768);
fprintf('Frame label %d, local frame %d/%d, %d archived RF samples matched.\n', ...
    requestedFrame,filenumber,sourceInfo.frameCount,sourceInfo.matchedSamples);
fprintf('%d originally center-only depths. %d RF samples at an ADC limit in the valid gate.\n', ...
    nnz(addedPair),sourceInfo.adcLimitSamples);
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
BackupFolder = fullfile(comparisonRoot, ...
    sprintf('comparison_%d_local%02d_%s',requestedFrame,filenumber,stamp));
[ok,msg,id] = mkdir(BackupFolder);
assert(ok && isempty(id),'Cannot create comparison folder. %s',msg);
fprintf('Output folder: %s\n',BackupFolder);
copyfile([mfilename('fullpath') '.m'],fullfile(BackupFolder,'PAelastography_SAFT_demo.m.txt'));

%% Reconstruct every method from the same input with and without CF
% Preserve all legacy output variables. The additional stacks are indexed
% by (A-line, sample, method). Store common-scale RF and envelopes as single
% precision after computing the depth profiles in double precision.
nMethods = numel(methodNames);
stackSize = [size(PA_input) nMethods];
rfSAFT = zeros(stackSize,'single');
rfCF = zeros(stackSize,'single');
envSAFT = zeros(stackSize,'single');
envCF = zeros(stackSize,'single');
rfGains = zeros(nMethods,2);
rmsByDepth = zeros(numel(valid),nMethods,2);
nSaftByDepth = zeros(numel(valid),nMethods);
for m = 1:nMethods
    p = methodParams{m};
    fprintf('Reconstructing %s (%d/%d) ...\n',methodNames{m},m,nMethods);
    [raw,plain,weighted,rawLog,plainLog,weightedLog] = ...
        PA_saft_pipeline(PA_input,p,filter,normalization);
    % Invert PA_SAFT's individual RF peak scaling before comparing images.
    % The filter, amplitude compensation and valid gate are common to all.
    [a,rfGains(m,1)] = commonEnvelope(PA_input,plain,plainLog,p,filter,normalization,false);
    [b,rfGains(m,2)] = commonEnvelope(PA_input,weighted,weightedLog,p,filter,normalization,true);
    rfSAFT(:,:,m) = single(plain*rfGains(m,1));
    rfCF(:,:,m) = single(weighted*rfGains(m,2));
    envSAFT(:,:,m) = single(a);
    envCF(:,:,m) = single(b);
    rmsByDepth(:,m,1) = sqrt(mean(a(:,valid).^2,1)).';
    rmsByDepth(:,m,2) = sqrt(mean(b(:,valid).^2,1)).';
    nSaftByDepth(:,m) = p.N_saft(1:numel(valid));
    switch methodNames{m}
        case 'Current'
            PA = raw; PA_saft = plain; PA_saft_cf = weighted;
            PA_filt_raw = rawLog; PA_filt_saft = plainLog; PA_filt_saft_cf = weightedLog;
            envCurrent = b;
        case 'Matched'
            PA_saft_cf_matched = weighted; PA_filt_saft_cf_matched = weightedLog;
            envMatched = b;
        case 'Smoothed'
            PA_saft_cf_smoothed = weighted; PA_filt_saft_cf_smoothed = weightedLog;
            envSmoothed = b;
    end
end
clear raw plain weighted rawLog plainLog weightedLog a b p m stackSize
assert(all(isfinite(rfGains(:)) & rfGains(:)>0));
scales = rfGains(1:3,2).';
expanded = addedPair(1:numel(valid));
% A single linear reference for all nine apertures and both beamformers.
aperturePeak = double(max(max(envSAFT(:,valid,:),[],'all'),max(envCF(:,valid,:),[],'all')));
[apertureSummary,apertureDepth,bandChanges] = compareApertures( ...
    methodNames,rmsByDepth,nSaftByDepth,z(valid).',valid.',expanded,envSAFT,envCF);
writetable(apertureSummary,fullfile(BackupFolder,'aperture_summary.csv'));
writetable(apertureDepth,fullfile(BackupFolder,'aperture_depth.csv'));
save(fullfile(BackupFolder,'aperture_results.mat'),'envCF','envSAFT','rfCF','rfSAFT', ...
    'methodNames','methodParams','rfGains','rmsByDepth','nSaftByDepth','bandChanges', ...
    'aperturePeak','valid','expanded','z','r1','da','dr','rp','fs','vs','filename','filter', ...
    'requestedFrame','filenumber','sourceInfo','calibrationFile','apertureFolder','zoomX','zoomY','-v6');
fprintf('RMS changes vs. the previous smoothed baseline (dB). These include both signal and background.\n');
disp(array2table(bandChanges(:,:,2),'RowNames',methodNames, ...
    'VariableNames',{'Full_CF','Shallow_CF','NearFocus_CF','Deep_CF'}));

%% Preserve the existing Cartesian display variables and orientation
L = ceil(max(r1));
x = linspace(-L,L,2048);
y = x;
[X,Y] = meshgrid(x,y);
T2 = atan2(X,Y);
R2 = sqrt(X.^2+Y.^2);
theta = da*(1:N_ascan)-pi;
toCart = @(image) interp2(theta,r1,image.',T2,R2,'linear',0);
PA_cartesian = unitPeak(toCart(PA_filt_raw));
PA_saft_cartesian = unitPeak(toCart(PA_filt_saft));
PA_saft_cf_cartesian = unitPeak(toCart(PA_filt_saft_cf));
PA_saft_cf_matched_cartesian = unitPeak(toCart(PA_filt_saft_cf_matched));
PA_saft_cf_smoothed_cartesian = unitPeak(toCart(PA_filt_saft_cf_smoothed));
clear X Y

%% Keep the original three-method summaries and displays
depthRMS = rmsByDepth(:,1:3,2);
depthResults = table(valid.',z(valid).',expanded,depthRMS(:,1),depthRMS(:,2),depthRMS(:,3), ...
    dbRatio(depthRMS(:,3),depthRMS(:,1)),dbRatio(depthRMS(:,3),depthRMS(:,2)), ...
    'VariableNames',{'Sample','Depth_mm','ExpandedAperture','Current_RMS','Matched_RMS', ...
    'Smoothed_RMS','SmoothedVsCurrent_dB','SmoothedVsMatched_dB'});
summary = bandComparison(depthResults);
disp(summary);
writetable(depthResults,fullfile(BackupFolder,'depth_comparison.csv'));
writetable(summary,fullfile(BackupFolder,'band_summary.csv'));
displayPeak = max([max(envCurrent(:,valid),[],'all'),max(envMatched(:,valid),[],'all'), ...
    max(envSmoothed(:,valid),[],'all')]);
% Keep the original display and the linear comparison separate.
save(fullfile(BackupFolder,'reconstructions.mat'),'PA_input','PA','PA_saft','PA_saft_cf', ...
    'PA_saft_cf_matched','PA_saft_cf_smoothed','PA_filt_raw','PA_filt_saft','PA_filt_saft_cf', ...
    'PA_filt_saft_cf_matched','PA_filt_saft_cf_smoothed','PA_cartesian','PA_saft_cartesian', ...
    'PA_saft_cf_cartesian','PA_saft_cf_matched_cartesian','PA_saft_cf_smoothed_cartesian', ...
    'envCurrent','envMatched','envSmoothed','displayPeak','scales','x','y','z','theta','r1', ...
    'requestedFrame','filenumber','sourceInfo','SAFT_param','SAFT_param_matched','SAFT_param_smooth', ...
    'filter','normalization','delay_multiplier','calibrationFile','fs','vs','rp','zoomX','zoomY','-v6');

%% Figures
legacy = {PA_cartesian,PA_saft_cartesian,PA_saft_cf_cartesian,PA_saft_cf_smoothed_cartesian};
plotDemo(legacy,x,y,filter.db,requestedFrame,filenumber,BackupFolder);
common = {toCart(envCurrent),toCart(envMatched),toCart(envSmoothed)};
plotShared(common,x,y,displayPeak,filter.db,zoomX,zoomY,requestedFrame,BackupFolder);
plotDepth(depthResults,displayPeak,BackupFolder);
plotFocus({envCurrent,envMatched,envSmoothed},z,depthResults,displayPeak,filter.db,BackupFolder);
clear T2 R2 toCart common legacy same S F

%% All presets on one common scale, without individual display normalization
plotApertureViews(envSAFT,'SAFT',methodNames,x,y,theta,r1,aperturePeak,filter.db, ...
    zoomX,zoomY,requestedFrame,BackupFolder);
plotApertureViews(envCF,'SAFT-CF',methodNames,x,y,theta,r1,aperturePeak,filter.db, ...
    zoomX,zoomY,requestedFrame,BackupFolder);
plotApertureFocus(envCF,methodNames,z,z(valid(expanded)),aperturePeak,filter.db,BackupFolder);
plotApertureDepth(rmsByDepth,nSaftByDepth,methodNames,z(valid).',expanded,BackupFolder);
plotBandChanges(bandChanges,methodNames,requestedFrame,BackupFolder);
fprintf('Finished. Results saved in %s\n',BackupFolder);

function [rf,localIndex,info] = readElastography(dataFolder,archiveRoot,fileID,label,valid)
% Frames in this file are 2730 x 1000 little-endian doubles.
file = fullfile(dataFolder,[fileID 'PA.bin']);
assert(isfile(file),'PA binary not found at %s',file);
src = dir(file);
frameBytes = 2730*1000*8;
assert(isscalar(src) && mod(src.bytes,frameBytes)==0 && src.bytes>0, ...
    'Expected complete 2730-by-1000 double frames in %s.',file);
validateattributes(label,{'numeric'},{'scalar','integer','positive'});
info.file = file;
info.frameCount = src.bytes/frameBytes;
info.matchedSamples = 0;
info.archive = '';
localIndex = label;
if label>info.frameCount
    % Do not assume that the first frame of a cropped file is label 1200.
    % Read the stored numerical CData, without opening the archived figure.
    info.archive = fullfile(archiveRoot,num2str(label),'raw_PA_signal.fig');
    assert(isfile(info.archive),'No archive for frame %d. Choose a local index from 1 to %d.', ...
        label,info.frameCount);
    H = load(info.archive,'-mat','hgS_070000');
    reference = archivedImage(H.hgS_070000);
    assert(isequal(size(reference),[2500 1000]),'Unexpected archived RF dimensions.');
    localIndex = [];
    for k = 1:info.frameCount
        trial = ReadFileOutputPA(dataFolder,k,fileID,2730);
        if isequal(trial(valid,:),reference(valid,:))
            localIndex = k;
            info.matchedSamples = numel(valid)*1000;
            break
        end
    end
    assert(~isempty(localIndex),'No exact RF match to archive %d. Choose an available local frame.',label);
end
rf = ReadFileOutputPA(dataFolder,localIndex,fileID,2730);
assert(isequal(size(rf),[2730 1000]),'Incomplete PA frame.');
rf(1:200,:) = 0;
rf = rf(1:2500,:).';
end

function a = archivedImage(nodes)
a = [];
for i = 1:numel(nodes)
    node = nodes(i);
    if strcmp(node.type,'image') && isfield(node.properties,'CData') && ...
            isequal(size(node.properties.CData),[2500 1000])
        a = node.properties.CData;
        return
    end
    if isfield(node,'children') && ~isempty(node.children)
        a = archivedImage(node.children);
        if ~isempty(a), return; end
    end
end
end

function a = unitPeak(a)
m = max(abs(a(:)));
assert(isfinite(m) && m>0,'No finite signal in the reconstruction.');
a = a/m;
end

function [env,gain] = commonEnvelope(raw,cf,displayImage,p,f,normalizeDepth,applyCF)
% Recover the omitted global peak factor using the exact aperture at one
% nonzero point, then check against the original pipeline on every pixel.
[~,position] = max(abs(cf(:)));
[line,iz] = ind2sub(size(cf),position);
row = iz-p.Nsz;
n = double(p.N_saft(row))-1;
offsets = -n:n;
lines = mod(line-1+offsets,size(raw,1))+1;
samples = repmat(iz,size(lines));
neighbors = offsets~=0;
samples(neighbors) = round(iz+p.time_delay(row,abs(offsets(neighbors))));
v = raw(sub2ind(size(raw),lines,samples));
if applyCF
    coherence = abs(sum(v))^2/(numel(v)*sum(abs(v).^2));
    profile = p.norm_saftcf;
else
    coherence = 1;
    profile = p.norm_saft;
end
unscaled = mean(v)*coherence/p.amp_norm(row);
gain = unscaled/cf(position);
kernel = fir2(f.n,f.f,f.m);
env = abs(hilbert(conv2(cf,kernel(:).','same').')).';
check = log_compress(env,f.db);
if normalizeDepth
    rows = p.Nsz+1:p.Nez;
    check(:,rows) = check(:,rows)./reshape(profile,1,[]);
end
assert(max(abs(check(:)-displayImage(:)))<1e-7,'Envelope differs from PA_saft_pipeline.');
env = env*gain;
end

function db = dbRatio(value,reference)
db = 20*log10(max(value,realmin)./max(reference,realmin));
end

function T = bandComparison(D)
masks = {true(height(D),1),D.Sample<min(D.Sample(D.ExpandedAperture)), ...
    D.ExpandedAperture,D.Sample>max(D.Sample(D.ExpandedAperture))};
labels = ["Full gate";"Shallower";"Near focus";"Deeper"];
stats = zeros(numel(masks),8);
for k = 1:numel(masks)
    use = masks{k};
    rms = sqrt(mean(D{use,{'Current_RMS','Matched_RMS','Smoothed_RMS'}}.^2,1));
    stats(k,:) = [min(D.Depth_mm(use)) max(D.Depth_mm(use)) nnz(use) rms ...
        dbRatio(rms(3),rms(1)) dbRatio(rms(3),rms(2))];
end
T = [table(labels,'VariableNames',{'Band'}) array2table(stats,'VariableNames', ...
    {'MinDepth_mm','MaxDepth_mm','SamplesPerLine','Current_RMS','Matched_RMS', ...
     'Smoothed_RMS','SmoothedVsCurrent_dB','SmoothedVsMatched_dB'})];
end

function plotDemo(images,x,y,db,label,idx,dest)
fig = figure('Color','w','Name','Elastography PA reconstructions','Position',[30 40 1060 975]);
L = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
title(L,{sprintf('Elastography PA   |   Frame %d   |   Local index %d',label,idx), ...
    sprintf('Original %g dB log compression and depth gain, each image scaled to its peak',db)});
names = {'Raw PA','Current SAFT','Current SAFT-CF','Smoothed SAFT-CF'};
for k=1:4
    ax = nexttile(L);
    imagesc(ax,x,y,images{k},[0 1]); axis(ax,'image'); title(ax,names{k});
    ax.FontSize = 11;
end
colormap(fig,hot(256)); cb = colorbar(ax); cb.Layout.Tile = 'east';
cb.Label.String = 'Relative display intensity';
xlabel(L,'x (mm)'); ylabel(L,'y (mm)');
exportgraphics(fig,fullfile(dest,'demo_reconstructions.png'),'Resolution',160);
end

function plotShared(images,x,y,peak,db,zoomX,zoomY,label,dest)
fig = figure('Color','w','Name','SAFT-CF on a common amplitude scale','Position',[30 30 1490 970]);
L = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
title(L,{sprintf('SAFT-CF   |   Frame %d   |   Common envelope reference',label), ...
    'All panels share one peak before post-log depth gain. Cyan boxes show the detail below.'});
names = {'Current geometry','Geometry with matched aperture','Smoothed delays'};
for k=1:3
    img = dbRatio(images{k},peak);
    ax = nexttile(L,k);
    imagesc(ax,x,y,img,[-db 0]); axis(ax,'image'); title(ax,names{k});
    ax.FontSize = 11;
    rectangle(ax,'Position',[zoomX(1) zoomY(1) diff(zoomX) diff(zoomY)], ...
        'EdgeColor',[.12 .92 .93],'LineWidth',1.15);
    ax = nexttile(L,k+3);
    imagesc(ax,x,y,img,[-db 0]); axis(ax,'image');
    xlim(ax,zoomX); ylim(ax,zoomY); ax.FontSize = 11;
end
colormap(fig,hot(256)); cb = colorbar(ax); cb.Layout.Tile = 'east';
cb.Label.String = 'Envelope relative to common maximum (dB)';
xlabel(L,'x (mm)'); ylabel(L,'y (mm)');
exportgraphics(fig,fullfile(dest,'cf_comparison.png'),'Resolution',165);
end

function plotDepth(D,peak,dest)
fig = figure('Color','w','Name','SAFT-CF versus acoustic depth','Position',[50 65 1140 710]);
L = tiledlayout(fig,2,1,'Padding','compact','TileSpacing','compact');
title(L,{'SAFT-CF envelope across all 1,000 A-lines', ...
    'The shaded interval uses three lines in the matched and smoothed methods, one in the current demo.'});
depth = D.Depth_mm;
range = [min(depth(D.ExpandedAperture)) max(depth(D.ExpandedAperture))];
colors = [.065 .31 .63;.04 .54 .43;.87 .29 .04];
% 13 RF samples span 0.1 mm. Average squared envelope before the logarithm.
r = sqrt(movmean([D.Current_RMS D.Matched_RMS D.Smoothed_RMS].^2,13,1));
for j = 1:2
    ax = nexttile(L); hold(ax,'on');
    if j==1
        y = dbRatio(r,peak);
        labels = {'Current geometry','Matched aperture','Smoothed delays'};
        ylabel(ax,'RMS relative to common peak (dB)');
    else
        y = dbRatio(r(:,3),r(:,1:2));
        labels = {'Smoothed vs. current','Smoothed vs. matched aperture'};
        yline(ax,0,'-','Color',[.38 .42 .48],'HandleVisibility','off');
        ylabel(ax,'RMS change (dB)');
    end
    limits = [min(y(:))-.65 max(y(:))+.65];
    patch(ax,range([1 2 2 1]),limits([1 1 2 2]),[.91 .94 .97], ...
        'EdgeColor','none','HandleVisibility','off');
    for k = 1:size(y,2)
        style = '-';
        if k==2, style='--'; end
        plot(ax,depth,y(:,k),style,'Color',colors(k,:),'LineWidth',1.4,'DisplayName',labels{k});
    end
    xline(ax,15,':','15 mm','LabelOrientation','horizontal','HandleVisibility','off');
    ylim(ax,limits); xlim(ax,depth([1 end])); grid(ax,'on'); ax.GridAlpha=.12; ax.FontSize=11;
    legend(ax,'Location','northoutside','Orientation','horizontal','Box','off');
end
xlabel(L,'Depth from the probe surface (mm)   |   13-sample moving RMS for display');
exportgraphics(fig,fullfile(dest,'cf_depth.png'),'Resolution',155);
end

function plotFocus(envelopes,z,D,peak,db,dest)
% Unwrap the full circumference at the focus. Use the same dB reference
% as the Cartesian detail, without interpolation or post-log gain.
band = D.Depth_mm(D.ExpandedAperture);
rows = z>=min(band)-1.5 & z<=max(band)+1.5;
fig = figure('Color','w','Name','Aperture change near focus','Position',[40 50 1340 875]);
L = tiledlayout(fig,3,1,'Padding','compact','TileSpacing','compact');
title(L,{'SAFT-CF at the focus   |   All 1,000 A-lines on a common scale', ...
    'Between the dashed lines, the current method uses one A-line and the other two methods use three.'});
names = {'Current geometry','Geometry with matched aperture','Smoothed delays'};
for j = 1:3
    ax = nexttile(L);
    imagesc(ax,1:size(envelopes{j},1),z(rows),dbRatio(envelopes{j}(:,rows).',peak),[-db 0]);
    title(ax,names{j}); ax.FontSize = 11;
    yline(ax,[min(band) max(band)],'--','Color',[.22 .87 .92],'LineWidth',.9);
    if j<3, ax.XTickLabel = []; end
end
colormap(fig,hot(256)); cb = colorbar(ax); cb.Layout.Tile = 'east';
cb.Label.String = 'Envelope relative to common maximum (dB)';
xlabel(L,'A-line number'); ylabel(L,'Acoustic depth from the probe surface (mm)');
exportgraphics(fig,fullfile(dest,'cf_focus.png'),'Resolution',165);
end

function methods = loadApertures(folder,names,current,matched,smoothed,nSamples)
% Verify the all-frame wire tables and guard against a second 1.5x scaling.
% Keep the original delay in every loaded table. Unsupported depths have
% the fallback entries assigned by run_wirephantom_SAFT_aperture.
methods = cell(1,numel(names));
methods(1:3) = {current,matched,smoothed};
for j=4:numel(names)
    file = fullfile(folder,[names{j} '.mat']);
    assert(isfile(file),'Missing calibration file %s.',file);
    s = load(file,'SAFT_param','method','train','opt');
    assert(strcmp(s.method,names{j}) && s.opt.RefitAll && numel(s.train)==251 && all(s.train(:)), ...
        'Expected a 251-frame all-depth calibration in %s.',file);
    p = s.SAFT_param;
    check = p;
    check.N_saft = matched.N_saft;
    check.time_delay = matched.time_delay;
    assert(isequaln(check,matched),'Geometry or compensation mismatch in %s.',file);
    K = double(p.N_saft(:))-1;
    grid = (p.Nsz+1:p.Nez)';
    assert(isequal(size(p.time_delay),size(matched.time_delay)) && ...
        numel(K)==numel(grid) && all(K>=1 & K<=34 & K==fix(K)), ...
        'Invalid aperture dimensions in %s.',file);
    active = (1:34)<=K;
    src = round(grid+p.time_delay(:,1:34));
    assert(all(src(active)>200 & src(active)<=nSamples),'Invalid active RF index in %s.',file);
    methods{j} = p;
end
assert(isequal(methods{4}.N_saft,matched.N_saft),'RefitOnly must preserve the matched aperture.');
end

function [T,D,C] = compareApertures(names,rmsZ,N,depth,sample,expanded,plain,cf)
% Quantify on the common linear scale before log compression. Report depth
% bands, including the actual center-only interval of the original demo.
low = min(depth(expanded)); high = max(depth(expanded));
bands = [true(size(depth)),depth<low,expanded,depth>high];
bandName = ["Full gate" "Shallower" "Near focus" "Deeper"];
assert(all(sum(bands(:,2:end),2)==1),'Depth bands must partition the data.');
modes = ["SAFT" "SAFT-CF"];
D = table(sample,depth,expanded,'VariableNames',{'Sample','Depth_mm','NearFocus'});
T = table;
C = zeros(numel(names),4,2);
for mode=1:2
    if mode==1, env = plain; tag = 'SAFT'; else, env = cf; tag = 'CF'; end
    for i=1:numel(names)
        if mode==1
            D.([names{i} '_N_saft']) = N(:,i);
            D.([names{i} '_Lines']) = 2*N(:,i)-1;
        end
        D.([names{i} '_' tag '_RMS']) = rmsZ(:,i,mode);
        D.([names{i} '_' tag '_VsSmoothed_dB']) = dbRatio(rmsZ(:,i,mode),rmsZ(:,3,mode));
    end
    for b=1:4
        use = bands(:,b);
        cols = sample(use);
        level = sqrt(mean(rmsZ(use,:,mode).^2,1)).';
        C(:,b,mode) = dbRatio(level,level(3));
        ref = double(env(:,cols,3));
        % Relative L2 includes changes to spatial structure, even if the
        % RMS levels match. Neither measure estimates resolution or SNR.
        baseNorm = norm(ref,'fro');
        pct = zeros(numel(names),1);
        for i=1:numel(names)
            pct(i) = 100*norm(double(env(:,cols,i))-ref,'fro')/baseNorm;
        end
        lines = 2*N(use,:)-1;
        col = @(v) repmat(v,numel(names),1);
        Q = table(col(modes(mode)),string(names(:)),col(bandName(b)), ...
            col(min(depth(use))),col(max(depth(use))),col(nnz(use)), ...
            min(lines,[],1).',median(lines,1).',max(lines,[],1).',level, ...
            dbRatio(level,level(1)),C(:,b,mode),dbRatio(level,level(4)),pct, ...
            'VariableNames',{'Beamformer','Method','Band','MinDepth_mm','MaxDepth_mm', ...
            'SamplesPerLine','MinLines','MedianLines','MaxLines','RMS','VsCurrent_dB', ...
            'VsSmoothed_dB','VsRefitOnly_dB','RelativeL2VsSmoothed_pct'});
        T = [T;Q]; %#ok<AGROW>
    end
end
end

function plotApertureViews(stack,mode,names,x,y,theta,r,peak,db,zx,zy,label,dest)
% Interpolate the linear envelope before converting to dB. The archived
% orientation, radius convention and Cartesian zoom are unchanged.
for detail=0:1
    if detail==0
        ids = 1:numel(names);
        xx = linspace(x(1),x(end),768); yy = linspace(y(1),y(end),768);
        shape = [3 3]; wh = [1220 1090]; part = 'full';
        caption = 'Cyan box marks the detail view';
    else
        ids = [3 5:9];
        xx = linspace(zx(1),zx(2),400); yy = linspace(zy(1),zy(2),400);
        shape = [2 3]; wh = [1190 800]; part = 'detail';
        caption = 'Smoothed reference and five wire-calibrated apertures';
    end
    [xxq,yyq] = meshgrid(xx,yy);
    phi = atan2(xxq,yyq); rad = hypot(xxq,yyq);
    fig = figure('Color','w','Name',[mode ' | ' part],'Position',[45 45 wh]);
    L = tiledlayout(fig,shape(1),shape(2),'Padding','compact','TileSpacing','compact');
    title(L,{sprintf('Frame %d    |    %s    |    %s',label,mode,caption), ...
        sprintf('One linear envelope reference across both beamformers    |    %g dB range',db)});
    for j=ids
        polar = double(stack(:,:,j)).';
        cart = interp2(theta,r,polar,phi,rad,'linear',0);
        ax = nexttile(L);
        imagesc(ax,xx,yy,dbRatio(cart,peak),[-db 0]);
        axis(ax,'image'); ax.FontSize = 10; title(ax,names{j},'FontSize',12);
        if detail==0
            rectangle(ax,'Position',[zx(1) zy(1) diff(zx) diff(zy)], ...
                'EdgeColor',[.15 .92 .93],'LineWidth',1);
        end
    end
    colormap(fig,hot(256)); cb=colorbar(ax); cb.Layout.Tile='east';
    cb.Label.String = 'Envelope (dB)';
    xlabel(L,'x (mm)'); ylabel(L,'y (mm)');
    exportgraphics(fig,fullfile(dest,['aperture_' mode '_' part '.png']),'Resolution',135);
end
end

function plotApertureFocus(stack,names,z,band,peak,db,dest)
% Show the full 360-degree band on the acquired grid, free from Cartesian
% interpolation. Each image has the same angular and depth limits.
keep = z>=min(band)-1.5 & z<=max(band)+1.5;
fig = figure('Color','w','Name','Calibrated SAFT-CF near focus','Position',[55 40 1480 880]);
L = tiledlayout(fig,3,2,'Padding','compact','TileSpacing','compact');
title(L,{'SAFT-CF    |    Circumference near the 15 mm focus', ...
    'Cyan lines bound the band where the original aperture used only the center A-line'});
for j=[3 5:9]
    ax = nexttile(L);
    imagesc(ax,1:size(stack,1),z(keep),dbRatio(double(stack(:,keep,j)).',peak),[-db 0]);
    yline(ax,[min(band) max(band)],'--','Color',[.22 .87 .92],'LineWidth',.8);
    title(ax,names{j}); ax.FontSize = 10;
end
colormap(fig,hot(256)); cb=colorbar(ax); cb.Layout.Tile='east';
cb.Label.String='Envelope (dB)';
xlabel(L,'A-line number'); ylabel(L,'Depth from probe surface (mm)');
exportgraphics(fig,fullfile(dest,'aperture_CF_focus.png'),'Resolution',135);
end

function plotApertureDepth(rmsZ,N,names,z,expanded,dest)
fig = figure('Color','w','Name','Apertures and envelope changes','Position',[45 35 1230 900]);
L = tiledlayout(fig,3,1,'Padding','compact','TileSpacing','compact');
title(L,{'Aperture and RMS change relative to Smoothed', ...
    'Dotted lines mark the near-focus band. RMS display uses a 13-sample moving window.'});
colors = [.10 .14 .20;.03 .42 .72;.02 .57 .40;.83 .36 .05;.61 .17 .53;.38 .31 .73];
labels = {'Contributing A-lines','SAFT change (dB)','SAFT-CF change (dB)'};
style = {'-','-','-','-','-','--'};
for row=1:3
    ax=nexttile(L); hold(ax,'on');
    if row==1
        traces=2*N-1;
    else
        a=sqrt(movmean(rmsZ(:,:,row-1).^2,13,1));
        traces=dbRatio(a,a(:,3));
    end
    ids = [3 5:9];
    for j=1:numel(ids)
        i=ids(j);
        if row==1
            stairs(ax,z,traces(:,i),style{j},'Color',colors(j,:),'DisplayName',names{i},'LineWidth',1.45);
        else
            plot(ax,z,traces(:,i),style{j},'Color',colors(j,:),'LineWidth',1.25);
        end
    end
    xline(ax,[min(z(expanded)) max(z(expanded))],':','HandleVisibility','off', ...
        'Color',[.35 .36 .42],'LineWidth',1.25);
    xlim(ax,[min(z) max(z)]); ylabel(ax,labels{row}); grid(ax,'on'); ax.GridAlpha=.13;
    if row==1
        lg=legend(ax,'Orientation','horizontal','Box','off'); lg.Layout.Tile='south';
    end
end
xlabel(L,'Depth from the probe surface (mm)');
exportgraphics(fig,fullfile(dest,'aperture_depth.png'),'Resolution',140);
end

function plotBandChanges(C,names,label,dest)
fig=figure('Color','w','Name','Envelope RMS by band','Position',[40 50 1200 572]);
L=tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');
title(L,{sprintf('Frame %d    |    Envelope RMS change from Smoothed (dB)',label), ...
    'Blue indicates lower amplitude and orange indicates higher amplitude. RMS includes signal and background.'});
mx = max(1,ceil(max(abs(C(:)))*2)/2);
headers={'SAFT','SAFT-CF'};
for m=1:2
    ax=nexttile(L);
    imagesc(ax,C(:,:,m),[-mx mx]); title(ax,headers{m});
    ax.XTick=1:4; ax.XTickLabel={'Full depth','Shallower','Near focus','Deeper'};
    ax.YTick=1:numel(names); ax.YTickLabel=names; ax.TickLength=[0 0];
    ax.FontSize=11; box(ax,'off'); hold(ax,'on');
    for i=1:numel(names)
        for j=1:4
            val=C(i,j,m);
            ink=[.08 .14 .21];
            if abs(val)>.67*mx, ink=[1 1 1]; end
            if abs(val)<.005, str='0.00'; else, str=sprintf('%+.2f',val); end
            text(ax,j,i,str,'HorizontalAlignment','center','Color',ink, ...
                'FontSize',11,'FontWeight','bold');
        end
    end
    yline(ax,4.5,'-','Color',[.35 .40 .45]);
end
colormap(fig,interp1([0 .5 1],[.035 .26 .49;.96 .97 .98;.74 .25 .025],linspace(0,1,257)));
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='RMS change (dB)';
exportgraphics(fig,fullfile(dest,'aperture_bands.png'),'Resolution',135);
end
