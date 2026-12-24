function [R,runDir] = run_wirephantom_SAFT_envelope_gain(opt)
% Full-depth empirical Hilbert-envelope correction for the wire phantom.
% [R,folder] = run_wirephantom_SAFT_envelope_gain;
% run_wirephantom_SAFT_envelope_gain(PlotRun=folder) % replot without RF work
% run_wirephantom_SAFT_envelope_gain(Frames=50:10:300,MaxAbsGain_dB=18)
%
% Uses the paired linear peaks and the frozen acquisition, filter and SAFT
% tables from the 251-frame comparison. Hold the requested frames out of
% the response fit. This does not refit Peak50's aperture or delays.
% Correct each column of the linear Hilbert envelope, after beamforming
% and before any global display scaling. No legacy amp_norm or frame gain.
% The response includes saturated readings. It estimates recorded brightness
% through the focus, not the true pressure that caused those ADC readings.
%
% Frame MAT arrays env and envComp are [A-line x valid sample x method].
% R.gain is [valid sample x method]. Depth excludes the rotation radius.
% R.before and R.after are independently measured wire peaks, not a
% multiplication at a single target depth. Only image displays use a floor.
arguments
    opt.Frames (1,:) double {mustBeInteger,mustBePositive} = 50:10:300
    opt.MaxAbsGain_dB (1,1) double {mustBePositive} = 18
    opt.DisplayRange_dB (1,1) double {mustBePositive} = 45
    opt.RenderFrames (1,1) logical = true
    opt.MakePlots (1,1) logical = true
    opt.PlotRun (1,1) string = ""
    opt.PeakFile (1,1) string = ""
    opt.SettingsFile (1,1) string = ""
end
here=fileparts(mfilename('fullpath'));
root=fullfile(here,'wire_phantom_linear');
if strlength(opt.PlotRun)>0
    runDir=char(opt.PlotRun);
    S=load(fullfile(runDir,'results.mat'),'R');
    R=S.R;
    plotResults(R,runDir,opt);
    return
end
if strlength(opt.PeakFile)==0
    opt.PeakFile=fullfile(root,'amplitude_comparison_20261224_1652','paired_amplitudes.csv');
end
if strlength(opt.SettingsFile)==0
    opt.SettingsFile=fullfile(root,'uncompensated_20261224_164942_767','settings.mat');
end
S=load(opt.SettingsFile,'cfg','geometry','peak50','kernel');
c=S.cfg;
if isempty(which('ReadFilePAUS')) || ~strcmpi(which('ReadFilePAUS'),c.reader)
    assert(isfile(c.reader),'Cannot locate the original ReadFilePAUS.m at %s.',c.reader);
    oldPath=path;
    undo=onCleanup(@()path(oldPath)); %#ok<NASGU>
    addpath(fileparts(c.reader),'-begin');
end
assert(strcmpi(which('ReadFilePAUS'),c.reader) && isfile(c.inputFile), ...
    'Check the recorded reader and input file in the settings MAT.');
methods=["Conventional","Geometric","Peak50","Geometric_CF","Peak50_CF"];
names=["Conventional PA","Geometric SAFT","Peak50","Geometric SAFT-CF","Peak50-CF"];
A=readtable(opt.PeakFile,'VariableNamingRule','preserve');
frames=opt.Frames(:);
n=numel(frames); nm=numel(methods);
[found,idx]=ismember(frames,A.Frame);
assert(n>0 && all(found) && numel(unique(frames))==n && height(A)==numel(unique(A.Frame)), ...
    'Choose distinct test frames present in the paired peak table.');
valid=double(c.validDepth(:).');
z_mm=valid(:)*c.dz_mm;
assert(isequal(valid,(S.geometry.Nsz+1):(S.geometry.Nez-1)) && ...
    S.geometry.Nsz==S.peak50.Nsz && S.geometry.Nez==S.peak50.Nez);
U=A(idx,:);
assert(max(abs(U.CenterSample*c.dz_mm-U.Depth_mm))<1e-7,'Depth grid mismatch.');
fitMask=~ismember(A.Frame,frames) & A.Edge==0 & A.CroppedROI==0 & A.Calibrated==1;
C=fitResponses(A(fitMask,:),methods,z_mm,opt.MaxAbsGain_dB);
assert(isempty(intersect(C.trainingFrame,frames)));
runDir=fullfile(root,'envelope_gain',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
[ok,msg,id]=mkdir(runDir);
assert(ok && isempty(id),'Cannot create a unique run folder. %s',msg);
mkdir(fullfile(runDir,'frames'));
copyfile([mfilename('fullpath') '.m'],fullfile(runDir,'source.m.txt'));
copyfile(opt.PeakFile,fullfile(runDir,'paired_amplitudes.csv'));
copyfile(opt.SettingsFile,fullfile(runDir,'source_settings.mat'));
save(fullfile(runDir,'calibration.mat'),'C','methods','z_mm','valid','opt','-v7');
gain=C.gain;
writetable(array2table([z_mm gain],'VariableNames',cellstr(["Depth_mm",methods])), ...
    fullfile(runDir,'gain_by_depth.csv'));
fprintf('Output %s\n%d training frames, %d test frames\n',runDir,numel(C.trainingFrame),n);
fprintf('Envelope gain at all %d samples, %.3f to %.3f mm\n',numel(valid),z_mm(1),z_mm(end));

before=zeros(n,nm); after=before; zBefore=before; zAfter=before;
bgBefore=before; bgAfter=before; lineBefore=before; lineAfter=before;
edgeAfter=false(n,nm);
globalPeak=0;
expected=U{:,cellstr(methods)};
for k=1:n
    frame=frames(k);
    data=ReadFilePAUS(char(c.DataFolder),frame,c.fileID);
    input=double(data{1}(1:c.depthSamples,:).'); clear data
    input(:,1:200)=0;
    assert(isequal(size(input),[c.lines c.depthSamples]) && all(isfinite(input(:))));
    line=U.CenterLine(k); sample=U.CenterSample(k);
    rows=mod(line-1+(-c.roiHalfWidth:c.roiHalfWidth),c.lines)+1;
    cols=find(abs(valid-sample)<=c.roiHalfDepth);
    b=c.BackgroundOffsets(1):c.BackgroundOffsets(2);
    bgRows=mod(line-1+[-fliplr(b),b],c.lines)+1;
    bgCols=abs(valid-sample)<=c.BackgroundHalfDepth;
    env=zeros(c.lines,numel(valid),nm,'single');
    envComp=env;
    conventional=zeros(size(input));
    conventional(:,valid)=input(:,valid);
    [geometric,geometricCF]=formPair(input,S.geometry);
    [peak50,peak50CF]=formPair(input,S.peak50);
    signals={conventional,geometric,peak50,geometricCF,peak50CF};
    for j=1:nm
        filtered=conv2(signals{j},S.kernel(:).','same');
        fullEnv=abs(hilbert(filtered.')).';
        E=fullEnv(:,valid);
        % This line applies the measured response to EVERY A-line at EVERY depth.
        Ec=E.*gain(:,j).';
        assert(all(isfinite(Ec(:))) && all(Ec(:)>=0));
        [before(k,j),zBefore(k,j),lineBefore(k,j)]=peakInWindow(E,rows,cols,z_mm);
        [after(k,j),zAfter(k,j),lineAfter(k,j),edgeAfter(k,j)]=peakInWindow(Ec,rows,cols,z_mm);
        bgBefore(k,j)=std(E(bgRows,bgCols),0,'all');
        bgAfter(k,j)=std(Ec(bgRows,bgCols),0,'all');
        env(:,:,j)=single(E);
        envComp(:,:,j)=single(Ec);
        globalPeak=max([globalPeak,max(E(:)),max(Ec(:))]);
    end
    assert(max(abs(before(k,:)-expected(k,:))./expected(k,:))<1e-7, ...
        'Frame %d no longer reproduces the original linear peaks. Check the input and settings.',frame);
    clear signals conventional geometric geometricCF peak50 peak50CF input fullEnv filtered E Ec
    file=fullfile(runDir,'frames',sprintf('frame_%03d.mat',frame));
    save(file,'env','envComp','z_mm','valid','gain','methods','line','sample','frame','-v7','-nocompression');
    fprintf('%d/%d  frame %d   %.3f mm   Peak50-CF %.5f -> %.5f\n', ...
        k,n,frame,U.Depth_mm(k),before(k,end),after(k,end));
end

R=struct;
R.frame=frames; R.methods=methods; R.labels=names; R.globalPeak=globalPeak;
R.depth_mm=U.CenterSample*c.dz_mm; R.centerLine=U.CenterLine; R.centerSample=U.CenterSample;
R.z_mm=z_mm; R.gain=gain; R.calibration=C; R.options=opt;
R.before=before; R.after=after; R.depthBefore_mm=zBefore; R.depthAfter_mm=zAfter;
R.lineBefore=lineBefore; R.lineAfter=lineAfter; R.edgeAfter=edgeAfter;
R.bgStdBefore=bgBefore; R.bgStdAfter=bgAfter;
R.clipped=logical(U.Clip69); R.cropped=logical(U.CroppedROI);
R.clean=logical(U.Eligible); R.radius_mm=c.radius_mm; R.dTheta=c.dTheta;
R.maxRelError=max(abs(before-expected)./expected,[],'all');
T=table(frames,R.depth_mm,R.clipped,R.cropped,R.clean,'VariableNames', ...
    {'Frame','Depth_mm','Clip69','CroppedROI','Clean'});
for j=1:nm
    T.(methods(j)+"_Before")=before(:,j);
    T.(methods(j)+"_After")=after(:,j);
    T.(methods(j)+"_PeakChange_dB")=20*log10(after(:,j)./before(:,j));
    T.(methods(j)+"_NoiseChange_dB")=20*log10(bgAfter(:,j)./bgBefore(:,j));
    T.(methods(j)+"_PeakDepthAfter_mm")=zAfter(:,j);
    T.(methods(j)+"_EdgeAfter")=edgeAfter(:,j);
end
R.summary=table(methods(:),min(C.gain_dB,[],1).',max(C.gain_dB,[],1).', ...
    C.capHits(:),std(20*log10(before),1,1).',std(20*log10(after),1,1).', ...
    std(20*log10(before(R.clean,:)),1,1).',std(20*log10(after(R.clean,:)),1,1).', ...
    'VariableNames',{'Method','MinGain_dB','MaxGain_dB','CappedSamples', ...
    'SpreadBefore_dB','SpreadAfter_dB','CleanBefore_dB','CleanAfter_dB'});
save(fullfile(runDir,'results.mat'),'R','T','-v7');
writetable(T,fullfile(runDir,'wire_peaks.csv'));
writetable(R.summary,fullfile(runDir,'summary.csv'));
disp(R.summary)
fprintf('Peak agreement %.3g relative. %d clipped, %d clean. %d corrected peaks at ROI edges.\n', ...
    R.maxRelError,nnz(R.clipped),nnz(R.clean),nnz(edgeAfter));
if opt.MakePlots, plotResults(R,runDir,opt); end
end

function C=fitResponses(T,methods,z,limit)
% Estimate the recorded response, including clipped levels. Never divide
% by the amplitude of a test frame. Match the typical level of each method.
X=T{:,cellstr(methods)};
assert(all(isfinite(X(:)) & X(:)>0),'Expected positive wire peaks.');
[bin,~,group]=unique(round(T.Depth_mm*2)/2);
n=numel(bin); m=numel(methods);
C.trainingFrame=T.Frame; C.center_mm=bin; C.binDepth_mm=zeros(n,1);
C.n=zeros(n,1); C.clipped=zeros(n,1); C.binAmplitude=zeros(n,m);
for b=1:n
    I=group==b;
    C.binDepth_mm(b)=median(T.Depth_mm(I));
    C.n(b)=nnz(I); C.clipped(b)=nnz(T.Clip69(I));
    C.binAmplitude(b,:)=median(X(I,:),1);
end
assert(n>=4 && max(diff(C.binDepth_mm))<1.5,'Insufficient depth coverage for this frame split.');
Y=20*log10(C.binAmplitude);
% Light three-bin smoothing in dB. Preserve both measured endpoint levels.
Y(2:end-1,:)=(Y(1:end-2,:)+6*Y(2:end-1,:)+Y(3:end,:))/8;
zq=min(max(z,C.binDepth_mm(1)),C.binDepth_mm(end));
C.response_dB=interp1(C.binDepth_mm,Y,zq,'pchip');
C.reference=median(C.binAmplitude,1);
C.rawGain_dB=20*log10(C.reference)-C.response_dB;
C.gain_dB=min(max(C.rawGain_dB,-limit),limit);
C.gain=10.^(C.gain_dB/20);
C.capHits=sum(abs(C.rawGain_dB)>limit,1);
C.heldEndpoint=z~=zq;
assert(isequal(size(C.gain),[numel(z) m]) && all(isfinite(C.gain(:)) & C.gain(:)>0));
end

function [peak,depth,line,edge]=peakInWindow(E,rows,cols,z)
roi=E(rows,cols);
[peak,k]=max(roi(:));
[i,j]=ind2sub(size(roi),k);
depth=z(cols(j)); line=rows(i);
edge=i==1 || i==numel(rows) || j==1 || j==numel(cols);
end

function [saft,weighted] = formPair(raw,p)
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
nf = 2*double(p.N_saft(:)).'-1;
cf = abs(saft(:,z)).^2./(energy(:,z).*nf);
cf(isnan(cf)) = 0;
saft(:,z) = saft(:,z)./nf;
weighted = raw;
weighted(:,z) = saft(:,z).*cf;
saft(:,outside) = 0;
weighted(:,outside) = 0;
end

function plotResults(R,out,opt)
% Reuse one reference for all pixels, before and after, across methods.
raw=[.32 .39 .48]; fixed=[.00 .47 .45]; gold=[.78 .39 .04];
C=R.calibration; z=R.z_mm; nm=numel(R.methods);
[x,order]=sort(R.depth_mm);
fig=newFigure(1450,915);
L=tiledlayout(fig,3,2,'Padding','compact','TileSpacing','compact');
title(L,sprintf('Measured wire peaks before and after envelope correction  |  %d test frames',numel(x)));
subtitle(L,'Each peak was measured again after correction. Open orange circles flag RF clipping in the wire window.');
for j=1:nm
    ax=nexttile(L); hold(ax,'on');
    h1=plot(ax,x,R.before(order,j),'-o','Color',raw,'MarkerFaceColor',raw,'MarkerSize',3,'LineWidth',1.45);
    h2=plot(ax,x,R.after(order,j),'-o','Color',fixed,'MarkerFaceColor',fixed,'MarkerSize',3,'LineWidth',1.65);
    plot(ax,R.depth_mm(R.clipped),R.after(R.clipped,j),'o','Color',gold,'MarkerSize',7,'LineWidth',1.1);
    yline(ax,C.reference(j),':','Color',fixed,'LineWidth',1.1);
    xline(ax,15,':','Color',[.32 .35 .4]);
    xlim(ax,[6.4 20.5]); ylim(ax,[0 1.14*max([R.before(:,j);R.after(:,j);C.reference(j)])]);
    title(ax,R.labels(j)); grid(ax,'on'); ylabel(ax,'Linear peak (a.u.)'); xlabel(ax,'Depth (mm)');
    if j==1, legend(ax,[h1 h2],{'Before','After'},'Location','southwest','Orientation','horizontal'); end
end
ax=nexttile(L);
bar(ax,[R.summary.SpreadBefore_dB R.summary.SpreadAfter_dB],'grouped');
ax.ColorOrder=[raw;fixed]; ax.XTick=1:nm;
ax.XTickLabel={'PA','Geo','Peak50','Geo-CF','Peak50-CF'};
grid(ax,'on'); title(ax,'Variation across all test frames'); ylabel(ax,'Standard deviation (dB)');
legend(ax,{'Before','After'},'Location','northeast');
exportgraphics(fig,fullfile(out,'amplitude_before_after.png'),'Resolution',145);
close(fig);

fig=newFigure(1310,930);
L=tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
title(L,sprintf('Recorded response and full-depth gain  |  %d calibration frames',numel(C.trainingFrame)));
palette=[.21 .27 .35;.09 .37 .78;.88 .32 .07;.46 .25 .68;.00 .52 .39];
for panel=1:2
    ax=nexttile(L); hold(ax,'on'); h=gobjects(nm,1);
    for j=1:nm
        if panel==1
            y=10.^(C.response_dB(:,j)/20);
            plot(ax,C.binDepth_mm,C.binAmplitude(:,j),'o','MarkerSize',4,'Color',palette(j,:));
        else
            y=C.gain_dB(:,j);
        end
        h(j)=plot(ax,z,y,'Color',palette(j,:),'LineWidth',1.75);
    end
    grid(ax,'on'); xlim(ax,[z(1) z(end)]);
    xline(ax,15,':','Focus','LabelOrientation','horizontal');
    if panel==1
        ylabel(ax,'Linear peak (a.u.)'); title(ax,'Measured bin medians and smoothed response');
        legend(ax,h,cellstr(R.labels),'Location','northoutside','NumColumns',5);
    else
        ylabel(ax,'Gain (dB)'); title(ax,'Gain applied to every A-line'); yline(ax,0,'k:');
    end
end
ax=nexttile(L);
bar(ax,C.binDepth_mm,100*C.clipped./C.n,.8,'FaceColor',gold,'EdgeColor','none');
grid(ax,'on'); title(ax,'Clipping in the 69-line RF window limits calibration near focus');
ylim(ax,[0 105]); xlim(ax,[z(1) z(end)]); ylabel(ax,'Clipped frames (%)'); xlabel(ax,'Depth (mm)');
exportgraphics(fig,fullfile(out,'response_and_gain.png'),'Resolution',145);
close(fig);

% Each column of the overview is the depth profile of one test frame,
% maximized over the 101 A-lines around the wire. All valid depths remain.
n=numel(R.frame); map=zeros(numel(z),n,2);
if opt.RenderFrames && ~isfolder(fullfile(out,'images')), mkdir(fullfile(out,'images')); end
for k=1:n
    file=fullfile(out,'frames',sprintf('frame_%03d.mat',R.frame(k)));
    D=load(file,'env','envComp','line','sample');
    rows=mod(D.line-1+(-50:50),size(D.env,1))+1;
    map(:,k,1)=max(D.env(rows,:,end),[],1).';
    map(:,k,2)=max(D.envComp(rows,:,end),[],1).';
    if opt.RenderFrames, showFrame(R,k,D,out,opt.DisplayRange_dB); end
end
fig=newFigure(1230,720);
L=tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');
title(L,'Peak50-CF   |   All reconstructed depths');
subtitle(L,sprintf('Maximum over 101 A-lines per frame. Shared display from -%g to 0 dB.',opt.DisplayRange_dB));
labels=["Before","After"];
for b=1:2
    ax=nexttile(L);
    imagesc(ax,1:n,z,toDB(map(:,:,b),R.globalPeak),[-opt.DisplayRange_dB 0]);
    ticks=unique(round(linspace(1,n,min(n,9))));
    xticks(ax,ticks); xticklabels(ax,string(R.frame(ticks))); xlabel(ax,'Frame');
    ylabel(ax,'Depth (mm)'); title(ax,labels(b)); colormap(ax,hot(256));
    cb=colorbar(ax); cb.Label.String='dB';
end
exportgraphics(fig,fullfile(out,'peak50_cf_all_depths.png'),'Resolution',145);
close(fig);
end

function showFrame(R,k,D,out,range)
fig=newFigure(1640,660);
L=tiledlayout(fig,2,5,'Padding','compact','TileSpacing','compact');
flag="";
if R.clipped(k), flag="   |   RF clipping detected"; end
title(L,sprintf('Frame %d   |   Wire depth %.2f mm%s',R.frame(k),R.depth_mm(k),char(flag)));
subtitle(L,sprintf('Wire region on the acquired grid. One reference across all frames and methods, -%g to 0 dB.',range));
names=["Before","After"];
offsets=-28:28;
rows=mod(D.line-1+offsets,size(D.env,1))+1;
z=R.z_mm; cols=abs(z-R.depth_mm(k))<=.60;
for pass=1:2
    if pass==1, V=D.env; else, V=D.envComp; end
    for j=1:numel(R.methods)
        ax=nexttile(L);
        imagesc(ax,offsets,z(cols),toDB(V(rows,cols,j).',R.globalPeak),[-range 0]);
        colormap(ax,gray(256)); ylim(ax,R.depth_mm(k)+[-.60 .60]); ax.Color=[.24 .26 .30];
        if pass==1, title(ax,R.labels(j)); end
        if j==1, ylabel(ax,{char(names(pass)),'Depth (mm)'}); end
        if pass==2, xlabel(ax,'A-line offset'); end
    end
end
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='dB';
exportgraphics(fig,fullfile(out,'images',sprintf('frame_%03d.png',R.frame(k))),'Resolution',110);
close(fig);
end

function y=toDB(x,ref)
y=20*log10(max(double(x)/ref,realmin));
end

function f=newFigure(w,h)
f=figure('Visible','off','Color','w','Position',[20 30 w h]);
end
