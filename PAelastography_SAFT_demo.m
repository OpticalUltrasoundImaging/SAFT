% Peak50 SAFT-CF filter comparison on one archived PA elastography frame.
% Default: rows 1:3 of kernels and slices 1:3 of env and envComp are
% baseline (9-22.5 MHz), default A (5-20 MHz), and C (5-25 MHz).
% rf is one signed CF-weighted frame. Only the FIR passband changes.
% The same wire-calibrated envelope gain is used for all three filters.
% Set compareFilters=false to restore the earlier comparison described below.
compareFilters = true;
%
% Compare the same PA frame before and after wire-derived envelope gain.
% Archive label 1200 matches a local frame by its stored RF. To select a
% local frame directly, set requestedFrame to an index from 1 to 21.
%
% Both CF settings are reconstructed in one run. Conventional PA is the
% shared reference. The first three rf / env slices retain their original
% order, followed by geometric SAFT-CF and Peak50-CF. CF acts on RF before
% filtering. The wire gain acts only on the linear Hilbert magnitude.
%   env, envComp      [A-line x sample x method], same units and grid
%   gain              [valid sample x method], multiply, never divide
%   rfSum, envSum     original coherent sums, three unweighted channels
% Only samples indexed by valid are calibrated, displayed and analyzed.
% Images share one global peak and one dB range. No per-image scaling.
ParentFolder = fileparts(mfilename('fullpath'));
requestedFrame = 1200;
calibrationFolder = fullfile(ParentFolder,'wire_phantom_linear','envelope_gain', ...
    '20261224_172740_720');
displayRange_dB = 45;
% Only the PA binary lives in the experiment folder. Keep the archived
% frame references, calibrations and comparison outputs beside this script.
dataFolder = 'C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20261224_elastography';
filename = '013941';
rp = 6.2;                   % rotation radius (mm)
vs = 1500;                  % m/s
fs = 180e6;                 % Hz
dr = vs*1e3/fs;             % one-way acoustic distance in mm per sample
archiveRoot = fullfile(ParentFolder,'elastography');
comparisonRoot = fullfile(archiveRoot,'aperture_comparison');
methodNames = {'Conventional','Geometric','Peak50','Geometric_CF','Peak50_CF'};
labels = {'Conventional PA','Geometric SAFT','Peak50 SAFT','Geometric SAFT-CF','Peak50 SAFT-CF'};
useCF = [false false false true true]; % per slice
baseMethod = [1 2 3 2 3];              % map to raw sum stacks
zoomX = [-2 4];
zoomY = [14 20];
assert(strcmpi(which('ReadFileOutputPA'),fullfile(ParentFolder,'ReadFileOutputPA.m')), ...
    'Run from Taylor_SAFT to use its PA file reader.');

%% Load the two aperture and delay tables as stored, with no multiplier.
% The geometric control retains the original center-only focal band.
% For Peak50 retain the calibrated table, including its saved edge fallback.
geometryFile = fullfile(ParentFolder,'SAFT_param.mat');
peak50File = fullfile(ParentFolder,'SAFT_param_peak50.mat');
G = load(geometryFile,'SAFT_param');
P = load(peak50File,'SAFT_param','peak50');
geometry = G.SAFT_param;
peak50 = P.SAFT_param;
meta = P.peak50;
assert(strcmp(meta.method,'Peak50') && meta.fs_Hz==fs && meta.soundSpeed_m_s==vs && ...
    meta.rotationRadius_mm==rp && meta.linesPerTurn==1000 && meta.depthSamples==2500 && ...
    meta.focalDepth_mm==15 && abs(geometry.dr-dr)<1e-12 && abs(peak50.dr-dr)<1e-12 && ...
    geometry.Nsz==peak50.Nsz && geometry.Nez==peak50.Nez, ...
    'Check the geometry and the Peak50 acquisition grid.');
valid = (geometry.Nsz+1):(geometry.Nez-1);
rows = valid(:)-geometry.Nsz;
assert(isequal(meta.tableSample(rows),valid(:)),'Peak50 depth grid mismatch.');
peak50Calibrated = meta.calibrated(rows);
peak50Calibrated = peak50Calibrated(:);
F = load(fullfile(ParentFolder,'PA_filter.mat'),'filter');
filter = F.filter;
kernel = fir2(filter.n,filter.f,filter.m);

%% Reuse the wire gain without fitting to the elastography image.
gainFile = fullfile(calibrationFolder,'calibration.mat');
settingsFile = fullfile(calibrationFolder,'source_settings.mat');
W = load(gainFile,'C','z_mm','valid','methods');
S = load(settingsFile,'kernel','geometry','peak50','cfg');
depth_mm = valid(:)*dr;
assert(isequal(double(W.valid(:)),valid(:)) && max(abs(W.z_mm(:)-depth_mm))<1e-10 && ...
    S.cfg.lines==meta.linesPerTurn && S.cfg.depthSamples==meta.depthSamples && ...
    S.cfg.radius_mm==rp && S.cfg.fs_Hz==fs && S.cfg.soundSpeed_m_s==vs, ...
    'The wire gain belongs to a different depth or acquisition grid.');
% The gain was calibrated at 9-22.5 MHz and held fixed in the filter trial.
% Verify that reference separately from the new PA_filter.mat default.
baselineKernel = fir2(filter.n,[0 .1 .1 .25 .25 1],filter.m);
assert(numel(baselineKernel)==numel(S.kernel) && max(abs(baselineKernel(:)-S.kernel(:)))<1e-10 && ...
    isequaln(geometry.N_saft,S.geometry.N_saft) && isequaln(geometry.time_delay,S.geometry.time_delay) && ...
    isequaln(peak50.N_saft,S.peak50.N_saft) && isequaln(peak50.time_delay,S.peak50.time_delay), ...
    'Check the saved wire calibration against the baseline FIR and beamforming tables.');
[found,columns] = ismember(string(methodNames),string(W.methods));
assert(all(found) && numel(unique(columns))==numel(methodNames),'Wire gain methods do not match.');
gain = double(W.C.gain(:,columns));
assert(isequal(size(gain),[numel(valid) numel(methodNames)]) && ...
    all(isfinite(gain(:)) & gain(:)>0),'Invalid amplitude calibration.');
gain_dB = 20*log10(gain);
heldEndpoint = W.C.heldEndpoint(:);
clear S W

%% Read the input and keep the original archive-label check.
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
assert(isequal(size(PA_input),[meta.linesPerTurn meta.depthSamples]) && ...
    valid(1)>200 && valid(end)<size(PA_input,2),'Unexpected input or gate.');
fprintf('%d input samples at the ADC limit inside the reconstruction gate.\n', ...
    sourceInfo.adcLimitSamples);
stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
runType = 'envelope_gain';
if compareFilters, runType = 'peak50_filters'; end
BackupFolder = fullfile(comparisonRoot, ...
    sprintf('%s_%d_local%02d_%s',runType,requestedFrame,filenumber,stamp));
[ok,msg,id] = mkdir(BackupFolder);
assert(ok && isempty(id),'Cannot create comparison folder. %s',msg);
fprintf('Output folder: %s\n',BackupFolder);
copyfile([mfilename('fullpath') '.m'],fullfile(BackupFolder,'PAelastography_SAFT_demo.m.txt'));

copyfile(gainFile,fullfile(BackupFolder,'wire_calibration.mat'));

%% Default comparison: one Peak50-CF RF frame, three FIR filters, one gain.
if compareFilters
    % Same FIR order, design and band edges as compare_wirephantom_Peak50_filters.
    filterNames = {'Baseline','A','C'};
    bands_MHz = [9 22.5; 5 20; 5 25];
    filterLabels = {'Baseline   9-22.5 MHz','Filter A (default)   5-20 MHz','Filter C   5-25 MHz'};
    nFilters = size(bands_MHz,1);
    assert(filter.n==260,'Expected the order-260 filter used in the wire test.');
    kernels = zeros(nFilters,filter.n+1);
    for j=1:nFilters
        edge = bands_MHz(j,:)*1e6/(fs/2);
        kernels(j,:) = fir2(filter.n,[0 edge(1) edge(1) edge(2) edge(2) 1],[0 0 1 1 0 0]);
    end
    assert(max(abs(kernels(2,:)-kernel(:).'))<1e-12,'Expected Filter A (5-20 MHz) in PA_filter.mat.');
    kernels(2,:) = kernel(:).';
    % The stored wire gain is fixed across all three candidates.
    gain = gain(:,strcmp(methodNames,'Peak50_CF'));
    gain_dB = 20*log10(gain);
    useCF = true;
    methodNames = {'Peak50_CF'};
    [~,~,weighted] = circularSAFT(PA_input,peak50,valid);
    rf = zeros(size(PA_input));
    rf(:,valid) = weighted;
    clear weighted
    theta = da*(1:N_ascan)-pi;
    xPolar = sin(theta(:))*r1(valid);
    yPolar = cos(theta(:))*r1(valid);
    inZoom = xPolar>=zoomX(1) & xPolar<=zoomX(2) & yPolar>=zoomY(1) & yPolar<=zoomY(2);
    assert(any(inZoom(:)),'Detail rectangle lies outside the reconstruction.');
    clear xPolar yPolar
    % Only the acquired gate is used for measurement and display. Filtering
    % and the Hilbert transform still run along all 2500 samples.
    env = zeros([size(PA_input),nFilters]);
    envComp = zeros(size(env));
    compRmsByDepth = zeros(numel(valid),nFilters);
    compPeakByDepth = compRmsByDepth;
    fullRMS = zeros(nFilters,1); zoomRMS = fullRMS; fullPeak = fullRMS;
    depthResults = table(valid(:),depth_mm,gain,gain_dB,heldEndpoint, ...
        'VariableNames',{'Sample','Depth_mm','Gain','Gain_dB','GainEndpointHeld'});
    for j=1:nFilters
        e = linearEnvelope(rf,kernels(j,:));
        env(:,:,j) = e;
        e(:,valid) = e(:,valid).*gain.';
        envComp(:,:,j) = e;
        a = e(:,valid);
        assert(all(isfinite(a(:))) && max(a(:))>0,'Invalid compensated image.');
        fullPeak(j) = max(a(:));
        fullRMS(j) = sqrt(mean(a(:).^2));
        zoomRMS(j) = sqrt(mean(a(inZoom).^2));
        compRmsByDepth(:,j) = sqrt(mean(a.^2,1)).';
        compPeakByDepth(:,j) = max(a,[],1).';
        depthResults.([filterNames{j} '_RMS']) = compRmsByDepth(:,j);
        depthResults.([filterNames{j} '_Peak']) = compPeakByDepth(:,j);
    end
    clear a e
    globalPeak = max(fullPeak);  % one reference across all compensated images
    comparison = table(string(filterNames(:)),bands_MHz(:,1),bands_MHz(:,2), ...
        fullPeak,fullRMS,20*log10(fullRMS/fullRMS(1)),zoomRMS,20*log10(zoomRMS/zoomRMS(1)), ...
        'VariableNames',{'Filter','Low_MHz','High_MHz','Peak','FullRMS', ...
        'FullChange_dB','DetailRMS','DetailChange_dB'});
    disp(comparison);
    writetable(comparison,fullfile(BackupFolder,'summary.csv'));
    writetable(depthResults,fullfile(BackupFolder,'amplitude_by_depth.csv'));
    save(fullfile(BackupFolder,'reconstructions.mat'),'PA_input','rf','env','envComp', ...
        'filterNames','filterLabels','bands_MHz','kernels','filter','methodNames','useCF', ...
        'valid','depth_mm','z','r1','theta','dr','da','rp','vs','fs','peak50','peak50File', ...
        'peak50Calibrated','gain','gain_dB','heldEndpoint','gainFile','settingsFile', ...
        'sourceInfo','filename','requestedFrame','filenumber','displayRange_dB', ...
        'zoomX','zoomY','inZoom','globalPeak','comparison','depthResults', ...
        'compRmsByDepth','compPeakByDepth','-v7.3');
    plotFilters(envComp,filterLabels,valid,theta,r1,depth_mm,zoomX,zoomY, ...
        globalPeak,displayRange_dB,requestedFrame,compRmsByDepth,BackupFolder);
    fprintf('Finished. Results saved in %s\n',BackupFolder);
    return
end

%% Reconstruct each aperture once. Keep both the plain and CF-weighted RF.
nMethods = numel(methodNames);
params = {[],geometry,peak50};
sumNames = methodNames(1:3);
rfSum = zeros([size(PA_input),3]);
envSum = zeros(size(rfSum));
rf = zeros([size(PA_input),nMethods]);
env = zeros(size(rf));
rfSum(:,valid,1) = PA_input(:,valid);
rf(:,:,1) = rfSum(:,:,1);
nSaftByDepth = ones(numel(valid),nMethods);
for m = 2:3
    p = params{m};
    [summed,average,weighted] = circularSAFT(PA_input,p,valid);
    rfSum(:,valid,m) = summed;
    rf(:,valid,m) = average;
    rf(:,valid,m+2) = weighted;
    nSaftByDepth(:,m) = p.N_saft(rows);
    nSaftByDepth(:,m+2) = nSaftByDepth(:,m);
end
clear summed average weighted params p G P F
linesByDepth = 2*nSaftByDepth-1;
for m = 1:nMethods
    env(:,:,m) = linearEnvelope(rf(:,:,m),kernel);
end
envSum(:,:,1) = env(:,:,1);
for m = 2:3
    envSum(:,:,m) = linearEnvelope(rfSum(:,:,m),kernel);
end
% Use the measured response, including the focal region and the held
% endpoints from calibration.mat. The first and last uncalibrated RF
% samples outside valid are left unchanged and excluded from all views.
envComp = env;
envComp(:,valid,:) = env(:,valid,:) .* reshape(gain,1,numel(valid),nMethods);
assert(all(isfinite(envComp(:))) && all(isfinite(envSum(:))),'Invalid envelope values.');
globalPeak = max(max(env(:,valid,:),[],'all'),max(envComp(:,valid,:),[],'all'));
assert(globalPeak>0,'No positive amplitude in the reconstruction gate.');

%% Measure linear amplitudes on the polar grid, before display normalization.
theta = da*(1:N_ascan)-pi;
xPolar = sin(theta(:))*r1(valid);
yPolar = cos(theta(:))*r1(valid);
inZoom = xPolar>=zoomX(1) & xPolar<=zoomX(2) & yPolar>=zoomY(1) & yPolar<=zoomY(2);
assert(any(inZoom(:)),'Detail rectangle does not intersect the gate.');
clear xPolar yPolar
adcLimitCount = sum(PA_input(:,valid)<=-1 | PA_input(:,valid)>=1-1/32768,1).';
depthResults = table(valid(:),depth_mm,peak50Calibrated,adcLimitCount,heldEndpoint, ...
    'VariableNames',{'Sample','Depth_mm','Peak50Calibrated','ADC_limit_count','GainEndpointHeld'});
rmsByDepth = zeros(numel(valid),nMethods);
peakByDepth = rmsByDepth; meanByDepth = rmsByDepth;
compRmsByDepth = rmsByDepth; compPeakByDepth = rmsByDepth; compMeanByDepth = rmsByDepth;
sumRmsByDepth = zeros(numel(valid),numel(sumNames));
sumPeakByDepth = sumRmsByDepth;
fullRMS = zeros(nMethods,2); zoomRMS = fullRMS; fullPeak = fullRMS;
for m = 1:nMethods
    a = env(:,valid,m);
    b = envComp(:,valid,m);
    rmsByDepth(:,m) = sqrt(mean(a.^2,1)).';
    peakByDepth(:,m) = max(a,[],1).';
    meanByDepth(:,m) = mean(a,1).';
    compRmsByDepth(:,m) = sqrt(mean(b.^2,1)).';
    compPeakByDepth(:,m) = max(b,[],1).';
    compMeanByDepth(:,m) = mean(b,1).';
    fullRMS(m,:) = [sqrt(mean(a(:).^2)),sqrt(mean(b(:).^2))];
    zoomRMS(m,:) = [sqrt(mean(a(inZoom).^2)),sqrt(mean(b(inZoom).^2))];
    fullPeak(m,:) = [max(a(:)),max(b(:))];
    tag = methodNames{m};
    depthResults.([tag '_N_saft']) = nSaftByDepth(:,m);
    depthResults.([tag '_Lines']) = linesByDepth(:,m);
    depthResults.([tag '_RF_abs_peak']) = max(abs(rf(:,valid,m)),[],1).';
    depthResults.([tag '_Env_RMS']) = rmsByDepth(:,m);
    depthResults.([tag '_Env_peak']) = peakByDepth(:,m);
    depthResults.([tag '_Env_mean']) = meanByDepth(:,m);
    depthResults.([tag '_Gain']) = gain(:,m);
    depthResults.([tag '_Gain_dB']) = gain_dB(:,m);
    depthResults.([tag '_Comp_RMS']) = compRmsByDepth(:,m);
    depthResults.([tag '_Comp_peak']) = compPeakByDepth(:,m);
    depthResults.([tag '_Comp_mean']) = compMeanByDepth(:,m);
    if m<=numel(sumNames)
        s = envSum(:,valid,m);
        sumRmsByDepth(:,m) = sqrt(mean(s.^2,1)).';
        sumPeakByDepth(:,m) = max(s,[],1).';
        depthResults.([tag '_Sum_RF_abs_peak']) = max(abs(rfSum(:,valid,m)),[],1).';
        depthResults.([tag '_Sum_env_RMS']) = sumRmsByDepth(:,m);
        depthResults.([tag '_Sum_env_peak']) = sumPeakByDepth(:,m);
    end
end
clear a b s
assert(max(abs(compPeakByDepth-peakByDepth.*gain),[],'all')<1e-10*globalPeak && ...
    max(abs(compRmsByDepth-rmsByDepth.*gain),[],'all')<1e-10*globalPeak, ...
    'The measured correction does not match the wire gain.');
comparison = table(string(methodNames(:)),min(gain_dB,[],1).',max(gain_dB,[],1).', ...
    fullRMS(:,1),fullRMS(:,2),20*log10(fullRMS(:,2)./fullRMS(:,1)), ...
    zoomRMS(:,1),zoomRMS(:,2),20*log10(zoomRMS(:,2)./zoomRMS(:,1)), ...
    fullPeak(:,1),fullPeak(:,2),'VariableNames',{'Method','MinGain_dB','MaxGain_dB', ...
    'RMS_before','RMS_after','RMS_change_dB','DetailRMS_before','DetailRMS_after', ...
    'DetailRMS_change_dB','Peak_before','Peak_after'});
disp(comparison);
writetable(comparison,fullfile(BackupFolder,'summary.csv'));
writetable(depthResults,fullfile(BackupFolder,'amplitude_by_depth.csv'));
save(fullfile(BackupFolder,'reconstructions.mat'),'PA_input','rf','env','envComp','rfSum','envSum', ...
    'methodNames','sumNames','labels','useCF','baseMethod','valid','depth_mm','z','r1','theta','dr','da','rp','vs','fs', ...
    'geometry','peak50','geometryFile','peak50File','peak50Calibrated','linesByDepth', ...
    'nSaftByDepth','depthResults','rmsByDepth','peakByDepth','meanByDepth', ...
    'compRmsByDepth','compPeakByDepth','compMeanByDepth','comparison','inZoom', ...
    'sumRmsByDepth','sumPeakByDepth','filter','kernel','sourceInfo','filename', ...
    'gain','gain_dB','heldEndpoint','gainFile','settingsFile','globalPeak', ...
    'requestedFrame','filenumber','displayRange_dB','zoomX','zoomY','-v7.3');

%% Before and after views share the same reference across both CF settings.
plotAmplitudes(depth_mm,rmsByDepth,compRmsByDepth,gain_dB,labels,meta.focalDepth_mm,BackupFolder);
plotImages(env,envComp,labels,valid,theta,r1,depth_mm,zoomX,zoomY, ...
    globalPeak,displayRange_dB,requestedFrame,BackupFolder);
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

function [summed,average,weighted] = circularSAFT(input,p,valid)
% N_saft includes the center and ONE side. For output line i and offset k
% read i-k and i+k at the same signed, rounded time shift. Wrap at the seam.
% Gate output depths only. A delayed neighbor may lie outside that gate.
grid = valid(:);
rows = grid-p.Nsz;
K = double(p.N_saft(rows))-1;
K = K(:);
assert(all(K>=0 & K==fix(K)) && max(K)<=size(p.time_delay,2) && ...
    2*max(K)<size(input,1),'Invalid synthetic aperture.');
summed = input(:,valid);
energy = summed.^2;
for k = 1:max(K)
    idx = find(K>=k);
    src = round(grid(idx) + p.time_delay(rows(idx),k));
    assert(all(src>=1 & src<=size(input,2)),'Active delay outside input at offset %d.',k);
    samples = input(:,src);
    left = circshift(samples,k,1);
    right = circshift(samples,-k,1);
    summed(:,idx) = summed(:,idx) + left + right;
    energy(:,idx) = energy(:,idx) + left.^2 + right.^2;
end
count = (2*K+1).';
average = summed./count;
factor = summed.^2./(energy.*count);
factor(energy==0) = 0;
weighted = average.*factor;
end

function env = linearEnvelope(rf,kernel)
% Filter and Hilbert-transform along the full depth dimension of each A-line.
filtered = conv2(rf,kernel(:).','same');
env = abs(hilbert(filtered.')).';
end

function plotAmplitudes(z,before,after,gainDB,names,focus,dest)
fig = figure('Color','w','Name','Elastography amplitude by depth', ...
    'Position',[40 45 1460 960]);
L = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
title(L,'Linear Hilbert envelope amplitude across the 1,000 A-lines');
subtitle(L,'The dotted vertical line marks the 15 mm focus. Gain is estimated from the wire phantom.');
for j=1:numel(names)
    ax=nexttile(L); hold(ax,'on');
    h1=plot(ax,z,before(:,j),'Color',[.36 .42 .53],'LineWidth',1.05);
    h2=plot(ax,z,after(:,j),'Color',[.00 .50 .40],'LineWidth',1.2);
    xline(ax,focus,':k','HandleVisibility','off');
    title(ax,names{j}); xlim(ax,z([1 end])); grid(ax,'on');
    xlabel(ax,'Depth from probe surface (mm)'); ylabel(ax,'RMS (a.u.)');
    if j==1, legend(ax,[h1 h2],{'Before','After'},'Location','best','Orientation','horizontal'); end
end
ax=nexttile(L);
curves=plot(ax,z,gainDB,'LineWidth',1.45);
title(ax,'Applied gain'); grid(ax,'on'); xlim(ax,z([1 end]));
xline(ax,focus,':k','HandleVisibility','off');
xlabel(ax,'Depth from probe surface (mm)'); ylabel(ax,'Gain (dB)');
legend(ax,curves,{'PA','Geometric','Peak50','Geometric-CF','Peak50-CF'}, ...
    'Location','southwest','NumColumns',2,'FontSize',8);
exportgraphics(fig,fullfile(dest,'amplitude_by_depth.png'),'Resolution',145);
end

function plotImages(env,envComp,names,valid,theta,r,z,zx,zy,ref,rangeDB,label,dest)
% Interpolate the linear envelopes after applying gain on the native grid.
% All plots use a single 0 dB reference across both states and all methods.
states={'Before','After'};
limits=[-rangeDB 0];
nm=numel(names);
viewNames={'Full field','Detail'};
files={'comparison.png','detail.png'};
for view=1:2
    if view==1
        extent=ceil(max(r(valid)));
        x=linspace(-extent,extent,900);
        y=x;
    else
        x=linspace(zx(1),zx(2),450);
        y=linspace(zy(1),zy(2),450);
    end
    [X,Y]=meshgrid(x,y);
    angle=atan2(X,Y);
    radius=hypot(X,Y);
    fig=figure('Color','w','Name',viewNames{view},'Position',[30 40 1750 790]);
    L=tiledlayout(fig,2,nm,'TileSpacing','compact','Padding','compact');
    title(L,sprintf('PA elastography   |   Frame %d   |   %s',label,viewNames{view}));
    subtitle(L,sprintf('Wire envelope correction   |   Shared scale from -%g to 0 dB   |   Conventional PA is the common baseline',rangeDB));
    for state=1:2
        if state==1, V=env; else, V=envComp; end
        for j=1:nm
            % Repeat the last A-line at -pi to close the angular seam.
            polar=V([end 1:end],valid,j).';
            cart=interp2([-pi theta],r(valid),polar,angle,radius,'linear',0);
            ax=nexttile(L);
            imagesc(ax,x,y,20*log10(max(cart./ref,realmin)),limits);
            axis(ax,'image');
            if state==1, title(ax,names{j}); end
            if j==1, ylabel(ax,{states{state},'y (mm)'}); end
            if state==2, xlabel(ax,'x (mm)'); end
            if view==1
                rectangle(ax,'Position',[zx(1) zy(1) diff(zx) diff(zy)], ...
                    'EdgeColor',[.15 .92 .93],'LineWidth',1);
            end
        end
    end
    colormap(fig,hot(256));
    cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='dB';
    exportgraphics(fig,fullfile(dest,files{view}),'Resolution',135);
end

fig=figure('Color','w','Name','Polar envelope before and after gain', ...
    'Position',[35 35 1510 1180]);
L=tiledlayout(fig,nm,2,'TileSpacing','compact','Padding','compact');
title(L,sprintf('PA elastography   |   Frame %d   |   Envelope on the acquired grid',label));
subtitle(L,sprintf('Depth from the probe surface in mm   |   Shared scale from -%g to 0 dB',rangeDB));
for j=1:nm
    for state=1:2
        if state==1, V=env; else, V=envComp; end
        ax=nexttile(L);
        imagesc(ax,1:size(env,1),z,20*log10(max(V(:,valid,j).'./ref,realmin)),limits);
        if j==1, title(ax,states{state}); end
        if state==1, ylabel(ax,names{j}); end
        if j==nm, xlabel(ax,'A-line number'); end
    end
end
colormap(fig,hot(256));
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='dB';
exportgraphics(fig,fullfile(dest,'polar_comparison.png'),'Resolution',130);
end

function plotFilters(E,names,valid,theta,r,z,zx,zy,ref,rangeDB,label,rmsDepth,dest)
% Interpolate linear envelopes, then convert to the common log scale.
limits = [-rangeDB 0];
fig = figure('Color','w','Name','Peak50-CF filter comparison','Position',[25 25 1520 1030]);
L = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
title(L,sprintf('PA elastography   |   Frame %d   |   Peak50 SAFT-CF with depth compensation',label));
subtitle(L,sprintf('Shared scale from -%g to 0 dB. Cyan boxes mark the region enlarged below.',rangeDB));
for detail=0:1
    if detail
        x=linspace(zx(1),zx(2),550); y=linspace(zy(1),zy(2),550);
    else
        extent=ceil(max(r(valid)));
        x=linspace(-extent,extent,1000); y=x;
    end
    [X,Y]=meshgrid(x,y);
    angle=atan2(X,Y); radius=hypot(X,Y);
    for j=1:numel(names)
        polar=E([end 1:end],valid,j).';
        cart=interp2([-pi theta],r(valid),polar,angle,radius,'linear',0);
        ax=nexttile(L);
        imagesc(ax,x,y,20*log10(max(cart/ref,realmin)),limits);
        axis(ax,'image');
        if detail
            xlabel(ax,'x (mm)');
        else
            title(ax,names{j});
            rectangle(ax,'Position',[zx(1) zy(1) diff(zx) diff(zy)], ...
                'EdgeColor',[.10 .95 .98],'LineWidth',1.1);
        end
        if j==1, ylabel(ax,'y (mm)'); end
    end
end
colormap(fig,hot(256));
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='Envelope (dB)';
exportgraphics(fig,fullfile(dest,'comparison.png'),'Resolution',140);

fig = figure('Color','w','Name','Polar comparison','Position',[35 45 1520 900]);
L = tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
title(L,sprintf('Peak50 SAFT-CF   |   Frame %d   |   Depth-compensated envelopes',label));
for j=1:numel(names)
    ax=nexttile(L);
    imagesc(ax,1:size(E,1),z,20*log10(max(E(:,valid,j).'/ref,realmin)),limits);
    title(ax,names{j}); ylabel(ax,'Depth (mm)');
end
xlabel(L,'A-line number'); colormap(fig,hot(256));
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='Envelope (dB)';
exportgraphics(fig,fullfile(dest,'polar_comparison.png'),'Resolution',135);

fig=figure('Color','w','Name','Filter amplitudes','Position',[50 40 1250 630]);
ax=axes(fig);
ax.ColorOrder=[.17 .22 .32;.00 .46 .69;.84 .32 .05]; hold(ax,'on');
h=plot(ax,z,rmsDepth,'LineWidth',1.4);
xline(ax,15,':k','Focus','LabelOrientation','horizontal');
xlabel(ax,'Depth from probe surface (mm)'); ylabel(ax,'Linear envelope RMS (a.u.)');
grid(ax,'on'); xlim(ax,z([1 end]));
title(ax,sprintf('Frame %d   |   Compensated RMS over all 1,000 A-lines',label));
legend(ax,h,names,'Location','best','Box','off');
exportgraphics(fig,fullfile(dest,'amplitude_by_depth.png'),'Resolution',140);
end
