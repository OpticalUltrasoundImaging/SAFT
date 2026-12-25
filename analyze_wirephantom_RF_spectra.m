function [R,out] = analyze_wirephantom_RF_spectra(opt)
% Compare wire and background RF power spectra on the previous wire ROIs.
% [R,folder] = analyze_wirephantom_RF_spectra;
% analyze_wirephantom_RF_spectra(Frames=[60 150 250],RenderFrames=false)
% analyze_wirephantom_RF_spectra(PlotRun=folder) % replot saved results
%
% Use the ORIGINAL signed RF before the imaging FIR, Hilbert magnitude,
% envelope compensation, normalization or logarithm. Also reconstruct the
% RF averages and CF-weighted RF for the same aperture/delay tables. The
% conventional RF is the reference for assessing acquisition bandwidth.
% The FIR/Hilbert signals are used only to check the prior wire locations
% and to choose the supplemental peak A-line for each method.
%
% R.wire, R.adjacent and R.sameLine are one-sided PSD [RF units^2/MHz],
% indexed (frequency, frame, method). Each entire two-dimensional ROI
% averages the powers of its A-lines, never the signed RF across lines.
% R.peakWire and R.peakSameLine use only the wire peak A-line. Method 1
% uses the two adjacent ROIs. Method 2 uses separate contiguous sections
% on the signal A-lines excluding the complete wire ROI. No FFT crosses
% the gap. The wire ROI includes noise. Ratios are ROI/background power,
% not an estimate of pure signal after subtracting background power.
arguments
    opt.Frames (1,:) double {mustBePositive,mustBeInteger} = 50:10:300
    opt.RenderFrames (1,1) logical = true
    opt.PlotRun (1,1) string = ""
    opt.SweepFolder (1,1) string = ""
    opt.DataFile (1,1) string = ""
end
here=fileparts(mfilename('fullpath'));
root=fullfile(here,'wire_phantom_linear');
if strlength(opt.PlotRun)>0
    out=char(opt.PlotRun);
    Q=load(fullfile(out,'RF_spectra.mat'),'R'); R=Q.R;
    renderSpectra(R,out,opt.RenderFrames);
    return
end
if strlength(opt.SweepFolder)==0
    opt.SweepFolder=fullfile(root,'envelope_gain','20261224_172740_720');
end
% The wire run kept copies of the ROI coordinates and beamforming settings.
peakFile=fullfile(opt.SweepFolder,'paired_amplitudes.csv');
settings=fullfile(opt.SweepFolder,'source_settings.mat');
if ~isfile(peakFile) && ~isfile(settings)
    peakFile=fullfile(root,'amplitude_comparison_20261224_1652','paired_amplitudes.csv');
    settings=fullfile(root,'uncompensated_20261224_164942_767','settings.mat');
end
A=readtable(peakFile,'VariableNamingRule','preserve');
S=load(settings,'cfg','geometry','peak50','kernel');
c=S.cfg;
if strlength(opt.DataFile)==0, opt.DataFile=string(c.inputFile); end
frames=opt.Frames(:);
[ok,lookup]=ismember(frames,A.Frame);
assert(~isempty(frames) && all(ok) && numel(unique(frames))==numel(frames) && ...
    numel(unique(A.Frame))==height(A),'Use unique frame numbers from the saved wire sweep.');
A=A(lookup,:);
methods=["Conventional","Geometric","Peak50","Geometric_CF","Peak50_CF"];
labels=["Acquired PA","Geometric SAFT","Peak50","Geometric SAFT-CF","Peak50-CF"];
nf=length(frames); nm=length(methods);
valid=double(c.validDepth(:).');
assert(isequal(valid,(S.geometry.Nsz+1):(S.geometry.Nez-1)) && ...
    isequal(valid,(S.peak50.Nsz+1):(S.peak50.Nez-1)) && c.lines==1000 && ...
    c.depthSamples==2500 && c.fs_Hz==180e6,'Unexpected wire acquisition setup.');
assert(max(abs(A.CenterSample*c.dz_mm-A.Depth_mm))<1e-7,'Inconsistent stored wire depths.');
q=c.BackgroundOffsets(1):c.BackgroundOffsets(2);
wireOffsets=-c.roiHalfWidth:c.roiHalfWidth;
sideOffsets=[-fliplr(q),q];
allOffsets=[wireOffsets,sideOffsets];
assert(numel(unique(allOffsets))==numel(allOffsets) && max(abs(allOffsets))<c.lines/2);
iw=1:numel(wireOffsets); ia=numel(iw)+(1:numel(sideOffsets));
% Match the shortest complete ROI dimension. Hann main-lobe width,
% not the zero-padded grid spacing, limits frequency resolution.
L=2*c.BackgroundHalfDepth+1;
win=hann(L,'symmetric');
nfft=512;
Fs=c.fs_Hz/1e6;
f=(0:nfft/2)'*Fs/nfft;
band=c.passband_Hz/1e6;
assert(L<=nfft && L>=5 && numel(band)==2 && max(band)<Fs/2);
R=struct;
R.frame=frames; R.depth_mm=A.CenterSample*c.dz_mm;
R.methods=methods; R.labels=labels; R.f_MHz=f; R.fs_MHz=Fs; R.band_MHz=band;
R.nfft=nfft; R.window=win; R.ENBW_MHz=Fs*sum(win.^2)/sum(win)^2;
R.valid=valid; R.dz_mm=c.dz_mm; R.input=opt.DataFile;
R.peakFile=peakFile; R.settings=settings;
R.psdUnits='one-sided squared RF units per MHz';
R.wireOffsets=wireOffsets; R.sideOffsets=sideOffsets;
R.wire=zeros(numel(f),nf,nm);
R.adjacent=R.wire; R.sameLine=R.wire;
R.peakWire=R.wire; R.peakSameLine=R.wire;
R.peakLine=zeros(nf,nm); R.peakSample=zeros(nf,nm);
R.peakCheck=zeros(nf,nm);
R.regions=cell(nf,1);
R.clips=zeros(nf,3); R.crop=false(nf,1);
expected=A{:,cellstr(methods)};
fid=fopen(opt.DataFile,'r','ieee-be');
assert(fid>=0,'Cannot open %s.',opt.DataFile);
finish=onCleanup(@()fclose(fid));
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
out=fullfile(root,'rf_spectra',stamp);
[ok,msg,id]=mkdir(out);
assert(ok && isempty(id),'Cannot make a unique results directory. %s',msg);
copyfile([mfilename('fullpath') '.m'],fullfile(out,'source.m.txt'));
fprintf('Output %s\n',out);
fprintf('%d frames. %d-point Hann, %.2f MHz ENBW. Display grid %.3f MHz.\n', ...
    nf,L,R.ENBW_MHz,Fs/nfft);
for k=1:nf
    % Match ReadFilePAUS for 112221PAUS.bin. Use the first 2500 PA samples
    % per A-line, not the following ultrasound data or the envelope images.
    assert(fseek(fid,(frames(k)-1)*c.lines*8192*2,'bof')==0,'File seek failed.');
    data=fread(fid,[8192 c.lines],'uint16=>double');
    assert(size(data,2)==c.lines && numel(data)==8192*c.lines,'Incomplete RF frame.');
    input=data(1:c.depthSamples,:).'/32768-1; clear data
    input(:,1:200)=0;
    center=A.CenterLine(k); s=A.CenterSample(k);
    lines=mod(center-1+allOffsets,c.lines)+1;
    sig=valid(abs(valid-s)<=c.roiHalfDepth);
    adj=valid(abs(valid-s)<=c.BackgroundHalfDepth);
    assert(numel(adj)==L && numel(sig)>=L,'ROI too close to acquisition edge at frame %d.',frames(k));
    % All samples and window starts are absolute one-based depth indices.
    pre=valid(valid<sig(1)); post=valid(valid>sig(end));
    ws=starts(sig,L); wa=starts(adj,L);
    wp=starts(pre,L); wq=starts(post,L); wn=[wp wq];
    assert(~isempty(wn) && all(wn+L-1<sig(1) | wn>sig(end)) && ...
        all(wn>=valid(1) & wn+L-1<=valid(end)),'Invalid same-line noise windows.');
    roi=struct('frame',frames(k),'centerLine',center,'centerSample',s, ...
        'wireLines',lines(iw),'adjacentLines',lines(ia),'wireSamples',sig, ...
        'adjacentSamples',adj,'preSamples',pre,'postSamples',post, ...
        'wireStarts',ws,'adjacentStarts',wa,'preStarts',wp,'postStarts',wq, ...
        'shortSamplesOmitted',numel(pre)*isempty(wp)+numel(post)*isempty(wq));
    R.regions{k}=roi;
    R.crop(k)=numel(sig)<2*c.roiHalfDepth+1;
    conventional=input(lines,valid);
    rails=conventional<=-1 | conventional>=32767/32768;
    R.clips(k,:)=[nnz(rails(iw,ismember(valid,sig))),nnz(rails(ia,ismember(valid,adj))), ...
        nnz(rails(iw,~ismember(valid,sig)))];
    [g,gcf]=beamformSubset(input,lines,valid,S.geometry);
    [p,pcf]=beamformSubset(input,lines,valid,S.peak50);
    stack={conventional,g,p,gcf,pcf};
    for j=1:nm
        rf=zeros(numel(lines),c.depthSamples);
        rf(:,valid)=stack{j};
        % Verify ROI registration against the original saved envelope.
        filtered=conv2(rf(iw,:),S.kernel(:).','same');
        env=abs(hilbert(filtered.')).';
        [pk,ix]=max(env(:,sig),[],2);
        [value,peakRow]=max(pk);
        R.peakLine(k,j)=lines(peakRow);
        R.peakSample(k,j)=sig(ix(peakRow));
        R.peakCheck(k,j)=abs(value-expected(k,j))/expected(k,j);
        assert(R.peakCheck(k,j)<1e-7,'Wire mismatch at frame %d for %s.',frames(k),methods(j));
        % Welch power on signed RF, BEFORE filtering or envelope detection.
        Pw=windowPSD(rf(iw,:),ws,win,Fs,nfft);
        Pa=windowPSD(rf(ia,:),wa,win,Fs,nfft);
        Pn=windowPSD(rf(iw,:),wn,win,Fs,nfft);
        R.wire(:,k,j)=mean(Pw,2);
        R.adjacent(:,k,j)=mean(Pa,2);
        R.sameLine(:,k,j)=mean(Pn,2);
        R.peakWire(:,k,j)=Pw(:,peakRow);
        R.peakSameLine(:,k,j)=Pn(:,peakRow);
    end
    if k==1 || frames(k)==90
        R.example=struct('index',k,'wireRF',input(lines(iw),valid), ...
            'adjacentRF',input(lines(ia),valid));
    end
    fprintf('Frame %d, %.3f mm, %d same-line windows per trace, %d wire rail hits.\n', ...
        frames(k),R.depth_mm(k),numel(wn),R.clips(k,1));
end
clear finish
R.clipped=any(R.clips>0,2) | logical(A.Clip69);
R.clean=~R.clipped & ~R.crop & logical(A.Eligible);
R.regionsTable=regionTable(R);
[R.metrics,R.summary]=bandMetrics(R);
save(fullfile(out,'RF_spectra.mat'),'R','-v7');
writetable(R.regionsTable,fullfile(out,'regions.csv'));
writetable(R.metrics,fullfile(out,'frame_metrics.csv'));
writetable(R.summary,fullfile(out,'summary.csv'));
writeSpectra(R,out);
disp(R.summary);
fprintf('Unclipped complete frames %d/%d. Max relative peak mismatch %.3g.\n', ...
    nnz(R.clean),nf,max(R.peakCheck(:)));
renderSpectra(R,out,opt.RenderFrames);
fprintf('Finished. Results saved to %s\n',out);
end

function idx=starts(samples,L)
% Cover both ends with full windows and at least 50 percent overlap.
% Three windows on the wire include one centered within the signal ROI.
span=numel(samples)-L;
if span<0
    idx=[]; % a short residual section cannot support even one matched FFT
elseif span==0
    idx=samples(1);
else
    count=max(3,1+ceil(span/floor(L/2)));
    idx=unique(samples(1)+round(linspace(0,span,count)));
end
end

function P=windowPSD(rf,first,w,Fs,nfft)
% Each column is one A-line. First remove each window's DC component.
% Average *linear* power over windows. Fs is in MHz, so the density is
% per MHz. A batched FFT never mixes samples belonging to different lines.
m=size(rf,1); nw=numel(first);
assert(nw>0 && mod(nfft,2)==0);
L=numel(w);
idx=(0:L-1).'+first(:).';
x=reshape(rf(:,idx(:)).',L,nw*m);
x=(x-mean(x,1)).*w;
X=fft(x,nfft,1);
Q=abs(X(1:nfft/2+1,:)).^2/(Fs*sum(w.^2));
Q(2:end-1,:)=2*Q(2:end-1,:);
P=reshape(mean(reshape(Q,nfft/2+1,nw,m),2),nfft/2+1,m);
% Parseval check independent of FFT length and count of background windows.
energy=mean(sum(x.^2,1))/sum(w.^2);
assert(abs(mean(sum(P,1))*Fs/nfft-energy)<=1e-10*max(energy,eps),'Invalid PSD scaling.');
end

function [avg,weighted]=beamformSubset(input,lines,valid,p)
% Same circular aperture and signed delays as run_wirephantom_SAFT_linear.
% Only compute the requested output lines. Read neighbours from the full
% frame, including any valid delayed input beyond the reconstruction gate.
r=valid(:)-p.Nsz;
K=double(p.N_saft(r))-1; K=K(:);
summed=input(lines,valid);
energy=summed.^2;
for offset=1:max(K)
    ix=find(K>=offset);
    src=round(reshape(valid(ix),[],1)+p.time_delay(r(ix),offset));
    assert(all(src>=1 & src<=size(input,2)),'Invalid delay.');
    a=input(mod(lines-1-offset,size(input,1))+1,src);
    b=input(mod(lines-1+offset,size(input,1))+1,src);
    summed(:,ix)=summed(:,ix)+a+b;
    energy(:,ix)=energy(:,ix)+a.^2+b.^2;
end
count=(2*K+1).';
avg=summed./count;
cf=summed.^2./(energy.*count);
cf(energy==0)=0;
weighted=avg.*cf;
end

function T=regionTable(R)
n=numel(R.frame);
u=zeros(n,16);
for k=1:n
    q=R.regions{k};
    aa=q.adjacentLines; m=numel(aa)/2;
    u(k,:)=[q.centerLine q.centerSample q.wireLines([1 end]) q.wireSamples([1 end]) ...
        aa([1 m m+1 end]) q.adjacentSamples([1 end]) numel(q.wireStarts) ...
        numel(q.preStarts) numel(q.postStarts) q.shortSamplesOmitted];
end
T=table(R.frame,R.depth_mm,R.clipped,R.crop,R.clean,'VariableNames', ...
    {'Frame','Depth_mm','ClipFlag','Cropped','Clean'});
T=[T array2table([u R.clips],'VariableNames',{'CenterLine','CenterSample', ...
    'WireFirstLine','WireLastLine','WireFirstSample','WireLastSample', ...
    'LeftFirstLine','LeftLastLine','RightFirstLine','RightLastLine', ...
    'AdjacentFirstSample','AdjacentLastSample','WireWindowsPerLine', ...
    'PreWindowsPerLine','PostWindowsPerLine','ShortSamplesOmittedPerLine', ...
    'WireRailCount','AdjacentRailCount','OutsideWireRailCount'})];
end

function p=integrateBand(f,X,band)
% Interpolate the two exact band boundaries before trapezoidal integration.
grid=[band(1);f(f>band(1) & f<band(2));band(2)];
x=reshape(X,numel(f),[]);
p=reshape(trapz(grid,interp1(f,x,grid,'linear'),1),size(X,2),size(X,3));
end

function [T,B]=bandMetrics(R)
f=R.f_MHz; nm=numel(R.methods); n=numel(R.frame);
a=integrateBand(f,R.wire,R.band_MHz);
b=integrateBand(f,R.adjacent,R.band_MHz);
c=integrateBand(f,R.sameLine,R.band_MHz);
d=integrateBand(f,R.peakWire,R.band_MHz);
e=integrateBand(f,R.peakSameLine,R.band_MHz);
% The passband metric uses the SAME wire power for both denominators.
% The peak-only pair uses the same lateral background and the exact
% method-specific peak line for the same-line background.
T=table(repmat(R.frame,nm,1),repmat(R.depth_mm,nm,1), ...
    repelem(R.methods(:),n),repmat(R.clean,nm,1),repmat(R.clipped,nm,1), ...
    repmat(R.crop,nm,1),R.peakLine(:),R.peakSample(:),a(:),b(:),c(:),d(:),e(:), ...
    'VariableNames',{'Frame','Depth_mm','Method','Clean','Clipped','Cropped', ...
    'PeakLine','PeakSample','WirePower','AdjacentPower','SameLinePower', ...
    'PeakLineWirePower','PeakLineOutsidePower'});
T.WireOverAdjacent_dB=db10(T.WirePower./T.AdjacentPower);
T.WireOverSameLine_dB=db10(T.WirePower./T.SameLinePower);
T.SameLineOverAdjacent_dB=db10(T.SameLinePower./T.AdjacentPower);
T.PeakOverAdjacent_dB=db10(T.PeakLineWirePower./T.AdjacentPower);
T.PeakOverSameLine_dB=db10(T.PeakLineWirePower./T.PeakLineOutsidePower);
[~,idx]=max(R.wire,[],1); T.WirePeak_MHz=f(idx(:));
[~,idx]=max(R.adjacent,[],1); T.AdjacentPeak_MHz=f(idx(:));
[~,idx]=max(R.sameLine,[],1); T.SameLinePeak_MHz=f(idx(:));
[~,idx]=max(R.peakWire,[],1); T.PeakLinePeak_MHz=f(idx(:));
total=reshape(sum(R.wire,1),n,nm)*(f(2)-f(1));
T.WirePowerInBand_pct=100*a(:)./total(:);
B=table;
for group=["all","clean"]
    mask=true(n,1);
    if group=="clean", mask=R.clean; end
    if ~any(mask), continue; end
    for j=1:nm
        U=T(T.Method==R.methods(j) & repmat(mask,nm,1),:);
        peak=@(X) peakOfMedian(f,X(:,mask,j));
        row=table(group,R.methods(j),nnz(mask),peak(R.wire),peak(R.adjacent), ...
            peak(R.sameLine),peak(R.peakWire),median(U.WireOverAdjacent_dB), ...
            median(U.WireOverSameLine_dB),median(U.SameLineOverAdjacent_dB), ...
            median(U.PeakOverAdjacent_dB),median(U.PeakOverSameLine_dB), ...
            median(U.WirePowerInBand_pct), ...
            'VariableNames',{'Set','Method','N','WirePeak_MHz','AdjacentPeak_MHz', ...
            'SameLinePeak_MHz','PeakLinePeak_MHz','WireOverAdjacent_dB', ...
            'WireOverSameLine_dB','SameLineOverAdjacent_dB','PeakOverAdjacent_dB', ...
            'PeakOverSameLine_dB','WirePowerInBand_pct'});
        B=[B;row]; %#ok<AGROW>
    end
end
T=sortrows(T,{'Frame','Method'});
end

function value=peakOfMedian(f,X)
[~,i]=max(median(X,2));
value=f(i);
end

function y=db10(p)
y=10*log10(max(p,realmin));
end

function writeSpectra(R,out)
% File columns are linear PSD. Each row is one FFT grid point.
f=R.f_MHz; n=numel(f); nk=numel(R.frame); m=numel(R.methods);
T=table(repmat(repelem(R.frame,n),m,1),repmat(repelem(R.depth_mm,n),m,1), ...
    repelem(R.methods(:),n*nk),repmat(f,nk*m,1), ...
    R.wire(:),R.adjacent(:),R.sameLine(:),R.peakWire(:),R.peakSameLine(:), ...
    'VariableNames',{'Frame','Depth_mm','Method','MHz','Wire','Adjacent', ...
    'SameLine','PeakWire','PeakSameLine'});
writetable(T,fullfile(out,'spectra_per_MHz.csv'));
end

function renderSpectra(R,out,eachFrame)
allFrames=true(size(R.frame));
spectralPanels(R,allFrames,false,'All frames',fullfile(out,'spectra_all.png'));
if any(R.clean)
    spectralPanels(R,R.clean,false,'Unclipped, complete ROIs',fullfile(out,'spectra_clean.png'));
    spectralPanels(R,R.clean,true,'Unclipped, complete ROIs',fullfile(out,'spectra_peak_line.png'));
end
spectralPanels(R,allFrames,true,'All frames',fullfile(out,'spectra_peak_line_all.png'));
plotDepth(R,out);
plotRegions(R,out);
plotMaps(R,1,out);
plotMaps(R,numel(R.methods),out);
if ~eachFrame, return; end
dest=fullfile(out,'frames');
if ~isfolder(dest), mkdir(dest); end
for k=1:numel(R.frame)
    use=false(size(allFrames)); use(k)=true;
    note='';
    if R.clipped(k), note='   |   ADC clipping'; end
    if R.crop(k), note=[note '   |   Cropped ROI']; end %#ok<AGROW>
    heading=sprintf('Frame %d   |   %.2f mm%s',R.frame(k),R.depth_mm(k),note);
    spectralPanels(R,use,false,heading,fullfile(dest,sprintf('frame_%03d.png',R.frame(k))));
end
end

function spectralPanels(R,mask,peakOnly,caption,file)
f=R.f_MHz; band=R.band_MHz;
if peakOnly
    W=R.peakWire; N=R.peakSameLine; region='Peak A-line';
    tag={'Peak A-line','Adjacent ROIs','Other depths on peak line'};
else
    W=R.wire; N=R.sameLine; region='Full wire ROI';
    tag={'Wire ROI','Adjacent ROIs','Other depths on same A-lines'};
end
colors=[.12 .20 .32;.02 .42 .72;.85 .34 .08];
fig=figure('Visible','off','Color','w','Position',[25 35 1380 840]);
L=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(L,sprintf('%s   |   %s   |   RF spectra before filtering',region,caption));
suffix='';
if nnz(mask)>1, suffix=sprintf('Medians over %d frames. ',nnz(mask)); end
subtitle(L,sprintf('%sShading marks the %.1f to %.1f MHz imaging band. Bottom panels show ratios at each frequency.', ...
    suffix,band(1),band(2)));
for col=1:2
    j=1+(col-1)*(numel(R.methods)-1);
    wire=W(:,mask,j); adj=R.adjacent(:,mask,j); same=N(:,mask,j);
    Y=db10([median(wire,2),median(adj,2),median(same,2)]);
    ratios=[median(db10(wire./adj),2),median(db10(wire./same),2)];
    ax=nexttile(L,col); hold(ax,'on');
    set(ax,'ColorOrder',colors);
    h=plot(ax,f,Y,'LineWidth',1.8);
    title(ax,R.labels(j)); ylabel(ax,'PSD (dB re 1 RF unit^2/MHz)');
    grid(ax,'on'); xlim(ax,[0 f(end)]); xticks(ax,0:10:90);
    xlabel(ax,'Frequency (MHz)');
    lg=legend(ax,h,tag,'Location','best','Box','off','FontSize',9);
    lg.AutoUpdate='off'; shade(ax,band);
    ax=nexttile(L,col+2); hold(ax,'on');
    set(ax,'ColorOrder',colors(2:3,:));
    h=plot(ax,f,ratios,'LineWidth',1.7);
    grid(ax,'on'); xlim(ax,[0 f(end)]); xticks(ax,0:10:90);
    yline(ax,0,':k','HandleVisibility','off'); xlabel(ax,'Frequency (MHz)');
    ylabel(ax,'Power ratio (dB)'); title(ax,[region ' / background']);
    lg=legend(ax,h,{'1   Adjacent ROIs','2   Same A-lines'},'Location','best','Box','off','FontSize',9);
    lg.AutoUpdate='off'; shade(ax,band);
end
savePlot(fig,file);
end

function shade(ax,band)
yl=ylim(ax);
p=patch(ax,band([1 2 2 1]),yl([1 1 2 2]),[.90 .94 .88], ...
    'EdgeColor','none','HandleVisibility','off');
uistack(p,'bottom'); ylim(ax,yl); ax.Layer='top';
end

function plotDepth(R,out)
fig=figure('Visible','off','Color','w','Position',[25 40 1420 910]);
L=tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');
title(L,sprintf('Wire-to-background power ratio   |   %.1f to %.1f MHz',R.band_MHz));
subtitle(L,'The same wire ROI is used for both ratios. Open black circles mark ADC clipping. Squares mark a cropped wire ROI.');
for j=1:numel(R.methods)
    T=sortrows(R.metrics(R.metrics.Method==R.methods(j),:),'Depth_mm');
    z=T.Depth_mm;
    ax=nexttile(L); hold(ax,'on');
    h1=plot(ax,z,T.WireOverAdjacent_dB,'-o','Color',[.02 .42 .72],'LineWidth',1.5,'MarkerSize',4);
    h2=plot(ax,z,T.WireOverSameLine_dB,'-s','Color',[.85 .34 .08],'LineWidth',1.5,'MarkerSize',4);
    for y=[T.WireOverAdjacent_dB T.WireOverSameLine_dB]
        plot(ax,z(T.Clipped),y(T.Clipped),'ko','MarkerSize',8,'LineWidth',.7);
        plot(ax,z(T.Cropped),y(T.Cropped),'ks','MarkerSize',8,'LineWidth',.7);
    end
    xlim(ax,[6.4 20.5]); xline(ax,15,':k');
    xlabel(ax,'Wire depth (mm)'); ylabel(ax,'Power ratio (dB)');
    title(ax,R.labels(j)); grid(ax,'on');
    if j==1, legend(ax,[h1 h2],{'1   Adjacent ROIs','2   Same A-lines'},'Location','best'); end
end
ax=nexttile(L); hold(ax,'on');
for j=[1 numel(R.methods)]
    T=sortrows(R.metrics(R.metrics.Method==R.methods(j),:),'Depth_mm');
    plot(ax,T.Depth_mm,T.SameLineOverAdjacent_dB,'-o','LineWidth',1.4, ...
        'MarkerSize',4,'DisplayName',char(R.labels(j)));
end
xlim(ax,[6.4 20.5]); yline(ax,0,':k','HandleVisibility','off');
xlabel(ax,'Wire depth (mm)'); ylabel(ax,'Noise power ratio (dB)');
grid(ax,'on'); title(ax,'Same-line background / adjacent background');
legend(ax,'Location','best');
savePlot(fig,fullfile(out,'ratios_by_depth.png'));
end

function plotRegions(R,out)
% Use actual signed RF from one saved frame to show the region selection.
D=R.example; k=D.index; q=R.regions{k};
fig=figure('Visible','off','Color','w','Position',[25 50 1380 650]);
L=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
title(L,sprintf('RF regions   |   Frame %d   |   Wire depth %.2f mm',R.frame(k),R.depth_mm(k)));
subtitle(L,'Each bar is one A-line. The lower panel shows the wire center line. Only complete windows enter the spectra.');
z=R.valid*R.dz_mm;
c=[.12 .20 .32;.02 .42 .72;.85 .34 .08];
ax=nexttile(L); hold(ax,'on');
wire=ismember(R.valid,q.wireSamples); side=ismember(R.valid,q.adjacentSamples);
w=sqrt(mean(D.wireRF(:,wire).^2,2));
a=sqrt(mean(D.adjacentRF(:,side).^2,2));
bw=bar(ax,R.wireOffsets,w,1,'FaceColor',c(1,:),'EdgeColor','none');
ba=bar(ax,R.sideOffsets,a,1,'FaceColor',c(2,:),'EdgeColor','none');
set(ax,'YScale','log'); grid(ax,'on');
xlabel(ax,'A-line offset from the saved wire center'); ylabel(ax,'RF RMS (a.u.)');
title(ax,'1   Adjacent regions at the wire depth'); xlim(ax,[-95 95]);
legend(ax,[bw ba],{'Signal region','Background regions'},'Location','best');
ax=nexttile(L); hold(ax,'on');
y=D.wireRF(R.wireOffsets==0,:);
outside=false(size(R.valid));
for i=[q.preStarts q.postStarts]
    outside=outside | (R.valid>=i & R.valid<i+numel(R.window));
end
h2=plot(ax,z,maskedTrace(y,outside),'Color',c(3,:));
h1=plot(ax,z,maskedTrace(y,wire),'Color',c(1,:),'LineWidth',1.2);
xline(ax,z(find(wire,1)),':k'); xline(ax,z(find(wire,1,'last')),':k');
xlabel(ax,'Depth (mm)'); ylabel(ax,'RF amplitude (a.u.)'); grid(ax,'on'); xlim(ax,z([1 end]));
title(ax,sprintf('2   Other depths on the same A-lines   |   Example line %d',q.centerLine));
legend(ax,[h1 h2],{'Signal region','Background regions'},'Location','best');
savePlot(fig,fullfile(out,'roi_example.png'));
end

function y=maskedTrace(y,use)
y(~use)=NaN;
end

function plotMaps(R,j,out)
fig=figure('Visible','off','Color','w','Position',[20 45 1520 740]);
L=tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
title(L,sprintf('%s   |   Full-ROI RF power spectra by frame',R.labels(j)));
subtitle(L,'Each row is one frame. The two background maps share a color scale. White lines bound the imaging band. Asterisks mark ADC clipping.');
n=numel(R.frame);
tick=string(compose('%d   %.2f',R.frame,R.depth_mm));
tick(R.clipped)=tick(R.clipped)+" *";
Y={db10(R.wire(:,:,j).'),db10(R.adjacent(:,:,j).'),db10(R.sameLine(:,:,j).')};
names={'Wire ROI','1   Adjacent ROIs','2   Other depths on the same lines'};
noiseMax=max([max(Y{2}(:)) max(Y{3}(:))]);
for u=1:3
    ax=nexttile(L);
    if u==1, top=max(Y{1}(:)); else, top=noiseMax; end
    top=ceil(top/5)*5;
    imagesc(ax,R.f_MHz,1:n,Y{u},top+[-55 0]); colormap(ax,parula(256));
    if n==1, ylim(ax,[.5 1.5]); end
    yticks(ax,1:n); ax.FontSize=9;
    if u==1
        yticklabels(ax,tick); ylabel(ax,'Frame    Depth (mm)');
    else
        yticklabels(ax,[]);
    end
    title(ax,names{u}); xlabel(ax,'Frequency (MHz)');
    for x=R.band_MHz(:).', xline(ax,x,':w','LineWidth',1); end
    cb=colorbar(ax); cb.Label.String='PSD (dB re 1 RF unit^2/MHz)';
end
savePlot(fig,fullfile(out,['map_' char(R.methods(j)) '.png']));
end

function savePlot(fig,file)
exportgraphics(fig,file,'Resolution',130);
close(fig);
end
