function [R,out]=compare_wirephantom_Peak50_filters(opt)
% Compare five RF bandpasses with one fixed Peak50-CF reconstruction per frame.
% [R,folder] = compare_wirephantom_Peak50_filters;
% compare_wirephantom_Peak50_filters(Frames=[60 150 250])
% compare_wirephantom_Peak50_filters(PlotRun=folder) % regenerate figures
%
% The earlier wire run supplies the common ROI, delay table and depth gain.
% Filter the signed, CF-weighted RF, form the linear Hilbert envelope, then
% apply the same measured gain at every valid depth. No per-image scaling.
% Lateral FWHM uses the original gauss1 fit in A-line coordinates.
% Axial width is an additional half-height measurement on the peak trace.
% Primary background is the two adjacent strips. Also measure outside the
% wire ROI on the peak A-line. All reported metrics use linear envelopes.
arguments
    opt.Frames (1,:) double {mustBeInteger,mustBePositive} = 50:10:300
    opt.SweepFolder (1,1) string = ""
    opt.DataFile (1,1) string = ""
    opt.PlotRun (1,1) string = ""
end
here=fileparts(mfilename('fullpath'));
root=fullfile(here,'wire_phantom_linear');
if strlength(opt.PlotRun)>0
    out=char(opt.PlotRun);
    Q=load(fullfile(out,'filter_results.mat'),'R'); R=Q.R;
    makePlots(R,out);
    return
end
if strlength(opt.SweepFolder)==0
    opt.SweepFolder=fullfile(root,'envelope_gain','20261224_172740_720');
end
base=opt.SweepFolder;
S=load(fullfile(base,'source_settings.mat'),'cfg','peak50','kernel');
G=load(fullfile(base,'calibration.mat'),'methods','C','z_mm','valid');
A=readtable(fullfile(base,'paired_amplitudes.csv'),'VariableNamingRule','preserve');
B=readtable(fullfile(base,'wire_peaks.csv'),'VariableNamingRule','preserve');
c=S.cfg;
if strlength(opt.DataFile)==0, opt.DataFile=string(c.inputFile); end
frames=opt.Frames(:);
n=numel(frames);
[found,loc]=ismember(frames,A.Frame);
[checked,ref]=ismember(frames,B.Frame);
assert(n>0 && all(found & checked) && numel(unique(frames))==n, ...
    'Choose distinct frames from the compensated wire run (50:10:300).');
A=A(loc,:); B=B(ref,:);
valid=double(c.validDepth(:).');
depth=valid(:)*c.dz_mm;
gainCol=find(string(G.methods)=="Peak50_CF");
assert(isscalar(gainCol) && isequal(valid,double(G.valid(:).')) && ...
    max(abs(depth-G.z_mm(:)))<1e-10 && max(abs(A.Depth_mm-B.Depth_mm))<1e-7 && ...
    isequal(valid,(S.peak50.Nsz+1):(S.peak50.Nez-1)) && c.fs_Hz==180e6 && ...
    c.lines==1000 && c.depthSamples==2500,'Calibration or sample grid mismatch.');
assert(isempty(intersect(frames,G.C.trainingFrame)),'Test frame found in the depth gain training set.');
gain=G.C.gain(:,gainCol);
assert(all(isfinite(gain) & gain>0) && numel(gain)==numel(valid));
% Use the same order, FIR design and sample rate for all five filters.
bands=[9 22.5; 5 20; 7 18; 5 25; 8 16];
ids=["Current","A","B","C","D"];
labels=["Current   9-22.5 MHz","A   5-20 MHz","B   7-18 MHz","C   5-25 MHz","D   8-16 MHz"];
m=size(bands,1);
kernels=zeros(m,c.filterOrder+1);
for j=1:m
    b=bands(j,:)*1e6/(c.fs_Hz/2);
    kernels(j,:)=fir2(c.filterOrder,[0 b(1) b(1) b(2) b(2) 1],[0 0 1 1 0 0]);
end
assert(max(abs(kernels(1,:)-S.kernel(:).'))<1e-12,'Baseline filter mismatch.');
offsets=(-c.roiHalfWidth:c.roiHalfWidth).';
ds=-c.roiHalfDepth:c.roiHalfDepth;
b=c.BackgroundOffsets(1):c.BackgroundOffsets(2);
side=[-fliplr(b) b];
allOffsets=[offsets.' side];
iw=1:numel(offsets); ib=numel(iw)+(1:numel(side));
assert(numel(unique(allOffsets))==numel(allOffsets));
R=struct;
R.options=opt; R.frame=frames; R.depth_mm=A.CenterSample*c.dz_mm;
R.labels=labels; R.ids=ids; R.bands_MHz=bands;
R.kernels=kernels; R.fs_Hz=c.fs_Hz; R.valid=valid; R.gain=gain;
R.focalDepth_mm=c.focalDepth_mm; R.sampleDepth_mm=depth;
R.centerLine=A.CenterLine; R.centerSample=A.CenterSample;
R.clipped=logical(A.Clip69); R.cropped=logical(A.CroppedROI); R.clean=logical(B.Clean);
R.offsets=offsets; R.relativeDepth_mm=ds*c.dz_mm; R.sideOffsets=side;
R.roi=nan(numel(iw),numel(ds),n,m,'single');
R.lateral=zeros(numel(iw),n,m); R.gaussian=R.lateral;
R.axial=zeros(numel(valid),n,m,'single');
R.peakError=zeros(n,2);
storage=cell(n,m);
fid=fopen(opt.DataFile,'r','ieee-be');
assert(fid>=0,'Cannot read %s.',opt.DataFile);
done=onCleanup(@()fclose(fid));
out=fullfile(root,'peak50_filter_comparison',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
[ok,msg,id]=mkdir(out);
assert(ok && isempty(id),'Cannot create a new run folder. %s',msg);
copyfile([mfilename('fullpath') '.m'],fullfile(out,'source.m.txt'));
fprintf('Output %s\n',out);
fprintf('%d frames, %d filters, one fixed wire-derived gain.\n',n,m);
for k=1:n
    % 112221PAUS.bin is big-endian uint16 with 8192 samples per line.
    assert(fseek(fid,(frames(k)-1)*8192*c.lines*2,'bof')==0,'Seek failed.');
    dat=fread(fid,[8192 c.lines],'uint16=>double');
    assert(numel(dat)==8192*c.lines,'Incomplete frame %d.',frames(k));
    input=dat(1:c.depthSamples,:).'/32768-1; clear dat
    input(:,1:200)=0;
    lines=mod(A.CenterLine(k)-1+allOffsets,c.lines)+1;
    sample=A.CenterSample(k);
    inside=ismember(sample+ds,valid);
    wire=abs(valid-sample)<=c.roiHalfDepth;
    adjacent=abs(valid-sample)<=c.BackgroundHalfDepth;
    assert(nnz(inside)==nnz(wire) && nnz(adjacent)==2*c.BackgroundHalfDepth+1);
    % Keep every input line for delayed neighbours, compute only output
    % lines entering a metric. The full depth vector is filtered at once.
    rf=zeros(numel(lines),c.depthSamples);
    rf(:,valid)=peak50CF(input,lines,valid,S.peak50);
    for j=1:m
        y=conv2(rf,kernels(j,:),'same');
        e=abs(hilbert(y.')).';
        if j==1
            R.peakError(k,1)=abs(max(e(iw,valid(wire)),[],'all')/B.Peak50_CF_Before(k)-1);
        end
        env=e(:,valid).*gain.';
        roi=env(iw,wire);
        bg=env(ib,adjacent);
        [profile,indices]=max(roi,[],2);
        [peak,i]=max(profile);
        bins=find(wire);
        iz=bins(indices(i));
        trace=env(i,:).';
        if j==1
            R.peakError(k,2)=abs(peak/B.Peak50_CF_After(k)-1);
            assert(max(R.peakError(k,:))<1e-7,'Baseline does not reproduce frame %d.',frames(k));
        end
        assert(peak>0 && all(isfinite(env(:))),'Invalid reconstructed envelope.');
        pitch=(c.radius_mm+depth(iz))*c.dTheta;
        [model,gof,info]=fit(offsets,profile/peak,'gauss1');
        widthLines=2*sqrt(log(2))*abs(model.c1);
        R.roi(:,inside,k,j)=single(roi);
        R.lateral(:,k,j)=profile; R.gaussian(:,k,j)=peak*model(offsets);
        R.axial(:,k,j)=single(trace);
        axWidth=halfHeight(trace,iz,c.dz_mm);
        noiseStd=std(bg(:),0); noiseMean=mean(bg(:));
        same=trace(~wire);
        r=struct;
        r.Frame=frames(k); r.Depth_mm=R.depth_mm(k); r.Filter=ids(j);
        r.Low_MHz=bands(j,1); r.High_MHz=bands(j,2);
        r.Clipped=R.clipped(k); r.Cropped=R.cropped(k); r.Clean=R.clean(k);
        r.PeakLine=lines(i); r.PeakSample=valid(iz); r.PeakDepth_mm=depth(iz);
        r.PeakAtEdge=ismember(i,[1 numel(iw)]) || ismember(iz,bins([1 end]));
        r.PeakEnvelope=peak; r.Pitch_mm=pitch; r.FWHM_lines=widthLines;
        r.FWHM_mm=widthLines*pitch; r.AxialWidth_mm=axWidth;
        r.BelowTwoIntervals=widthLines<2; r.FitR2=gof.rsquare;
        r.FitConverged=info.exitflag>0; r.FitCenter_lines=model.b1;
        r.AdjacentStd=noiseStd; r.AdjacentMean=noiseMean;
        r.SNR_dB=20*log10(peak/max(noiseStd,eps));
        r.Contrast_dB=20*log10(peak/max(noiseMean,eps));
        r.SameLineStd=std(same,0); r.SameLineMean=mean(same);
        r.SameLineSNR_dB=20*log10(peak/max(r.SameLineStd,eps));
        r.SameLineContrast_dB=20*log10(peak/max(r.SameLineMean,eps));
        storage{k,j}=r;
    end
    fprintf('Frame %d, %.3f mm, %d of %d fits narrower than 2 A-line intervals\n', ...
        frames(k),R.depth_mm(k),sum(cellfun(@(r)r.BelowTwoIntervals,storage(k,:))),m);
end
clear done
T=struct2table(vertcat(storage{:}));
% storage is column major, so the first n records are the current filter.
fields={'FWHM_mm','AxialWidth_mm','SNR_dB','Contrast_dB','SameLineSNR_dB','SameLineContrast_dB'};
for j=1:numel(fields)
    key=fields{j};
    R.(key)=reshape(T.(key),n,m);
    d=R.(key)-R.(key)(:,1);
    T.(['Delta_' key])=d(:);
end
R.belowTwo=reshape(T.BelowTwoIntervals,n,m);
R.measurements=T;
R.summary=summarize(T,ids);
writetable(T,fullfile(out,'measurements.csv'));
writetable(R.summary,fullfile(out,'summary.csv'));
save(fullfile(out,'filter_results.mat'),'R','-v7');
disp(R.summary(:,{'Set','Filter','N','FWHM_mm','AxialWidth_mm','SNR_dB','Contrast_dB','BelowTwo'}));
fprintf('Max relative baseline peak error %.3g. %d unconverged fits, %d edge peaks.\n', ...
    max(R.peakError(:)),nnz(~T.FitConverged),nnz(T.PeakAtEdge));
makePlots(R,out);
fprintf('Saved to %s\n',out);
end

function weighted=peak50CF(input,lines,valid,p)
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

function width=halfHeight(y,peakIndex,step)
% Interpolate the two nearest half-amplitude crossings of the main lobe.
half=y(peakIndex)/2;
i=find(y(1:peakIndex)<half,1,'last');
j=find(y(peakIndex:end)<half,1,'first')+peakIndex-1;
if isempty(i) || isempty(j)
    width=NaN;
else
    left=i+(half-y(i))/(y(i+1)-y(i));
    right=j-1+(y(j-1)-half)/(y(j-1)-y(j));
    width=(right-left)*step;
end
end

function B=summarize(T,ids)
% Paired changes compare each candidate to the baseline on the same frame.
% Keep clipping and width sampling flags separate from the fit itself.
B=table;
for group=["all","clean"]
    use=true(height(T),1);
    if group=="clean", use=T.Clean; end
    if ~any(use), continue; end
    for j=1:numel(ids)
        U=T(use & T.Filter==ids(j),:);
        s=struct;
        s.Set=group; s.Filter=ids(j); s.N=height(U);
        s.FWHM_mm=median(U.FWHM_mm);
        s.AxialWidth_mm=median(U.AxialWidth_mm,'omitnan');
        s.SNR_dB=median(U.SNR_dB);
        s.Contrast_dB=median(U.Contrast_dB);
        s.SameLineSNR_dB=median(U.SameLineSNR_dB);
        s.SameLineContrast_dB=median(U.SameLineContrast_dB);
        s.DeltaFWHM_mm=median(U.Delta_FWHM_mm);
        s.DeltaAxial_mm=median(U.Delta_AxialWidth_mm,'omitnan');
        s.DeltaSNR_dB=median(U.Delta_SNR_dB);
        s.DeltaContrast_dB=median(U.Delta_Contrast_dB);
        s.DeltaSameLineSNR_dB=median(U.Delta_SameLineSNR_dB);
        s.DeltaSameLineContrast_dB=median(U.Delta_SameLineContrast_dB);
        s.SNRwins=nnz(U.Delta_SNR_dB>0); s.ContrastWins=nnz(U.Delta_Contrast_dB>0);
        s.NarrowerLateral=nnz(U.Delta_FWHM_mm<0); s.NarrowerAxial=nnz(U.Delta_AxialWidth_mm<0);
        s.BelowTwo=nnz(U.BelowTwoIntervals); s.MedianR2=median(U.FitR2);
        s.FitFailures=nnz(~U.FitConverged); s.EdgePeaks=nnz(U.PeakAtEdge);
        s.AxialTruncated=nnz(~isfinite(U.AxialWidth_mm));
        B=[B;struct2table(s)]; %#ok<AGROW>
    end
end
end

function makePlots(R,out)
palette=[.15 .20 .28; .00 .47 .68; .00 .56 .38; .84 .33 .05; .59 .27 .66];
markers={'o','s','^','d','v'};
[X,order]=sort(R.depth_mm);
keys={'FWHM_mm','AxialWidth_mm','SNR_dB','Contrast_dB'};
headings={'Lateral FWHM (Gaussian fit)','Axial width at half amplitude','SNR','Contrast'};
for page=1:3
    fig=figure('Color','w','Visible','off','Position',[40 40 1510 910]);
    L=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
    first=1;
    if page==1
        title(L,'Peak50 SAFT-CF with depth compensation   |   Adjacent background regions');
        filename='metrics_by_depth.png';
    elseif page==2
        first=2;
        title(L,'Paired changes from 9-22.5 MHz   |   Lower widths and higher SNR and contrast are preferable');
        filename='changes_by_depth.png';
    else
        title(L,'Peak50 SAFT-CF with depth compensation   |   Other depths on the peak A-line');
        filename='same_line_by_depth.png';
    end
    subtitle(L,'Top ticks mark RF clipping (gold) and cropped ROIs (black). The dotted vertical line marks the 15 mm focus.');
    for p=1:4
        ax=nexttile(L); hold(ax,'on');
        key=keys{p};
        if page==3 && p>2, key=['SameLine' key]; end
        y=R.(key);
        if page==2, y=y-y(:,1); end
        if p<=2, unit='Width (mm)'; else, unit='dB'; end
        if page==2, unit=['Change in ' lower(unit)]; unit=strrep(unit,'db','dB'); end
        h=gobjects(numel(R.ids),1);
        for j=first:numel(R.ids)
            h(j)=plot(ax,X,y(order,j),'-','Marker',markers{j},'MarkerSize',4.4, ...
                'Color',palette(j,:),'LineWidth',1.45,'MarkerFaceColor','w');
        end
        xline(ax,R.focalDepth_mm,':','Color',[.4 .45 .5],'HandleVisibility','off');
        if page==2, yline(ax,0,'--','Color',palette(1,:),'HandleVisibility','off'); end
        xlim(ax,[6.55 20.4]); xticks(ax,7:20);
        yr=ylim(ax); dy=diff(yr);
        ylim(ax,yr+[0 .10*dy]);
        for flag=1:2
            if flag==1, mask=R.clipped; color=[.77 .47 .02]; else, mask=R.cropped; color=[0 0 0]; end
            xx=R.depth_mm(mask).';
            if ~isempty(xx)
                plot(ax,[xx;xx],(yr(2)+dy*[.05;.10])*ones(1,numel(xx)), ...
                    'Color',color,'LineWidth',1.7,'HandleVisibility','off');
            end
        end
        grid(ax,'on'); ax.GridAlpha=.12; ax.FontSize=10;
        title(ax,headings{p}); xlabel(ax,'Wire depth (mm)'); ylabel(ax,unit);
        if p==1
            lg=legend(ax,h(first:end),cellstr(R.labels(first:end)), ...
                'Orientation','horizontal','Box','off','FontSize',11);
            lg.Layout.Tile='north';
        end
    end
    exportgraphics(fig,fullfile(out,filename),'Resolution',145); close(fig);
end
% The response chart uses the actual 261 coefficients, not ideal rectangles.
fig=figure('Color','w','Visible','off','Position',[40 40 1140 510]);
ax=axes(fig); hold(ax,'on');
for j=1:numel(R.ids)
    [H,f]=freqz(R.kernels(j,:),1,4096,R.fs_Hz);
    plot(ax,f*1e-6,20*log10(max(abs(H),eps)),'LineWidth',1.7,'Color',palette(j,:));
end
xlim(ax,[0 32]); ylim(ax,[-55 3]); grid(ax,'on');
title(ax,'Peak50 SAFT-CF   |   FIR magnitude responses');
xlabel(ax,'Frequency (MHz)'); ylabel(ax,'Magnitude (dB)');
legend(ax,cellstr(R.labels),'Location','eastoutside','Box','off');
exportgraphics(fig,fullfile(out,'filter_responses.png'),'Resolution',145); close(fig);
end
