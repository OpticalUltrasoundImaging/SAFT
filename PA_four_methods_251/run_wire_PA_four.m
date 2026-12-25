function [R,out]=run_wire_PA_four(opt)
% Matched four-method comparison on wire acquisition 112221PAUS.bin.
% [R,out]=run_wire_PA_four;  % frames 50:300, final 5-25 MHz
% [R,out]=run_wire_PA_four(DataFile="D:\data\112221PAUS.bin",Frames=[80 270]);
% plot_wire_PA_four(out); % regenerate plots from a saved run
% MATLAB R2023a with Signal Processing Toolbox and Curve Fitting Toolbox.
% Read-only calibration and raw inputs. Each rerun uses a new output folder.
% All four branches share the 5-25 MHz passband. The slope is an empirical
% effective spectral weighting and is not a measured receiver calibration.
arguments
    opt.Frames (1,:) double {mustBePositive,mustBeInteger}=50:300
    opt.Repo (1,1) string="C:\Users\Admin\OneDrive - Washington University in St. Louis\MATLAB codes\SAFT\20231107SAFT\Taylor_SAFT"
    opt.DataFile (1,1) string=""
    opt.OutputRoot (1,1) string=""
    opt.Lambda (1,1) double {mustBePositive,mustBeFinite}=0.005
    opt.SaveFull (1,1) logical=false
    opt.Plot (1,1) logical=true
end
here=fileparts(mfilename('fullpath'));
if strlength(opt.OutputRoot)==0, opt.OutputRoot=fullfile(here,'runs'); end

root=fullfile(opt.Repo,'wire_phantom_linear');
src=fullfile(root,'envelope_gain','20261224_172740_720');
S=load(fullfile(src,'source_settings.mat'),'cfg','peak50','geometry');
c=S.cfg;
if strlength(opt.DataFile)>0, c.inputFile=opt.DataFile; end
c.Frames=opt.Frames; c.displayRange_dB=50;
bands=repmat([5 25],4,1);
c.passband_Hz=bands*1e6; c.filterOrder=260;
assert(isfile(c.inputFile),'Cannot find the recorded wire acquisition.');
G=load(fullfile(src,'calibration.mat'),'C','valid','methods');
roi=readtable(fullfile(src,'paired_amplitudes.csv'),'VariableNamingRule','preserve');
Q=load(fullfile(opt.Repo,'SAFT_param_peak50.mat'),'SAFT_param'); p=Q.SAFT_param;
assert(isequaln(p.N_saft,S.peak50.N_saft) && isequaln(p.time_delay,S.peak50.time_delay));
Q=load(fullfile(opt.Repo,'SAFT_param.mat'),'SAFT_param'); geo=Q.SAFT_param;
assert(isequaln(geo.N_saft,S.geometry.N_saft) && isequaln(geo.time_delay,S.geometry.time_delay));
kernel=zeros(4,c.filterOrder+1);
for j=1:4
    edge=bands(j,:)/(c.fs_Hz/2e6);
    kernel(j,:)=fir2(c.filterOrder,[0 edge(1) edge(1) edge(2) edge(2) 1],[0 0 1 1 0 0]);
end
valid=double(G.valid(:).'); z=valid*c.dz_mm;
assert(c.fs_Hz==180e6 && c.lines==1000 && c.depthSamples==2500 && ...
    isequal(valid,double(c.validDepth(:).')) && isequal(valid,p.Nsz+1:p.Nez-1));
assert(isequal(valid,geo.Nsz+1:geo.Nez-1));
gNames=["Conventional","Geometric_CF","Peak50_CF","Peak50_CF"];
[ok,col]=ismember(gNames,string(G.methods)); assert(all(ok));
gain=double(G.C.gain(:,col)).';
assert(isequal(size(gain),[4,numel(valid)]) && all(isfinite(gain(:)) & gain(:)>0));
frames=opt.Frames(:); n=numel(frames);
[ok,ix]=ismember(frames,roi.Frame);
assert(n>0 && all(ok) && numel(unique(frames))==n,'Use distinct frames from 50:300.');
roi=roi(ix,:);
M=makeInverse(c.fs_Hz,8192,opt.Lambda);
short=["Conventional","GeometricCF","Peak50CF","Slope"];
methods=short+"25";
labels=["Conventional","Geometric + CF","Peak50 + CF","Slope + Peak50-CF"];
c.methodNames=methods; c.beamformer='PA, geometric-CF, Peak50-CF, linear-in-dB inverse Peak50-CF';
nm=numel(methods); nv=numel(valid);
out=fullfile(opt.OutputRoot,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out);
copyfile([mfilename('fullpath') '.m'],fullfile(out,'run_wire_PA_four.m.txt'));
if opt.SaveFull, mkdir(fullfile(out,'frames')); end
fprintf('Output folder %s\n',out);
offsets=(-c.roiHalfWidth:c.roiHalfWidth).'; ds=-c.roiHalfDepth:c.roiHalfDepth;
R=struct('options',opt,'frame',frames,'methods',methods,'labels',labels,'valid',valid, ...
    'z_mm',z,'sampleDepth_mm',(1:c.depthSamples)*c.dz_mm,'gain',gain,'gainNames',gNames,'short',short,'geo',geo,'bands_MHz',bands,...
    'peak50',p,'kernel',kernel,'model',M,'cfg',c,'offsets',offsets,'ds',ds);
R.depth_mm=roi.CenterSample*c.dz_mm;
R.centerLine=roi.CenterLine; R.centerSample=roi.CenterSample;
R.clip=logical(roi.Clip69); R.crop=logical(roi.CroppedROI);
R.clean=~(R.clip | R.crop);
R.roi=nan(numel(offsets),numel(ds),n,nm,'single');
R.axial=nan(nv,n,nm,'single'); R.profile=nan(numel(offsets),n,nm);
R.gauss=R.profile; R.maxEnv=zeros(n,nm);
R.fixedAxial=R.axial;
R.imageOffsets=(-32:32).'; R.imageDepth=-180:180;
R.image=nan(numel(R.imageOffsets),numel(R.imageDepth),n,nm,'single');
R.columnMethod=1:4; R.clipLines=roi.ClippedLines; R.clipSamples=roi.ClippedSamples;
R.pitch_mm=(R.depth_mm+c.radius_mm)*c.dTheta;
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
    % Apply the regularized inverse once per A-line to the fourth branch.
    xs=invertSlope(raw,M);
    env=zeros(c.lines,nv,nm,'single');
    if opt.SaveFull, signedRF=zeros(c.lines,nv,4,'single'); end
    imageLines=mod(line-1+R.imageOffsets,c.lines)+1;
    [inside,vi]=ismember(sample+R.imageDepth,valid);
    for branch=1:4
        rf=zeros(c.lines,c.depthSamples);
        switch branch
            case 1, rf(:,valid)=raw(:,valid);
            case 2, rf(:,valid)=saftCF(raw,geo,valid);
            case 3, rf(:,valid)=saftCF(raw,p,valid);
            case 4, rf(:,valid)=saftCF(xs,p,valid);
        end
        if opt.SaveFull, signedRF(:,:,branch)=single(rf(:,valid)); end
        j=branch;
        y=conv2(rf,kernel(j,:),'same');
        full=abs(hilbert(y.')).';
        e=full(:,valid).*gain(branch,:);
        assert(all(isfinite(e),'all') && max(e,[],'all')>0);
        env(:,:,j)=single(e);
        R.image(:,inside,k,j)=single(e(imageLines,vi(inside)));
        R.maxEnv(k,j)=max(e,[],'all');
        [r,patch,pr,curve,tr]=measureAxialWire(e,k,j,R);
        R.roi(:,:,k,j)=single(patch); R.axial(:,k,j)=single(tr);
        R.profile(:,k,j)=pr; R.gauss(:,k,j)=curve;
        r.Upper_MHz=bands(j,2); r.Branch=short(branch);
        storeRows{k,j}=r;
    end
    % Freeze the lateral location at the Peak50-CF 5-25 MHz peak. Track
    % the depth maximum inside the same wire ROI for all four methods.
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
        storeRows{k,j}.ClippedLines=R.clipLines(k);
        storeRows{k,j}.ClippedSamples=R.clipSamples(k);
        metrics=sidelobes(y,iz,c.dz_mm);
        names=fieldnames(metrics);
        for h=1:numel(names)
            name=names{h}; storeRows{k,j}.(name)=metrics.(name);
        end
        storeRows{k,j}.DeltaPeakSamples=valid(iz)-storeRows{k,3}.PeakSample;
    end
    assert(storeRows{k,3}.DeltaPeakSamples==0,'Unmatched anchor sample');
    if opt.SaveFull
        save(fullfile(out,'frames',sprintf('frame_%03d.mat',f)),'env','signedRF','valid','bands','methods','f','-v7.3');
    end
    fprintf('%3d/%d frame %3d %.2f mm    FWHM (um) %s\n',k,n,f,R.depth_mm(k),...
        mat2str(cellfun(@(r)r.FixedAxial_um,storeRows(k,:)),5));
end
clear finish
T=struct2table(vertcat(storeRows{:}));
R.globalPeak=max(R.maxEnv,[],'all'); R.measurements=T;
R.pairs=pairedStatistics(T,methods,c.focalDepth_mm);
R.summary=summaryFour(T,methods,c.focalDepth_mm);
writetable(R.summary,fullfile(out,'summary.csv'));
id=M.bin; response=table(M.freq_MHz.',M.W(id).',M.H(id).',M.regA(id).',...
    'VariableNames',{'MHz','Window','SlopeH','SlopeGain'});
writetable(response,fullfile(out,'frequency_response.csv'));
save(fullfile(out,'wire_results.mat'),'R','-v7.3');
writetable(T,fullfile(out,'wire_measurements.csv'));
writetable(R.pairs,fullfile(out,'wire_paired.csv'));
disp(R.pairs(R.pairs.Group=="Usable",{'Base','Test','N','DeltaAxial_um','Reduction_pct','Narrower'}));
if opt.Plot, plot_wire_PA_four(out); end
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
regA=W.*H./(H.^2+lambda);
assert(max(abs(regA(2:end)-fliplr(regA(2:end))))<1e-12);
assert(max(regA)<=1/(2*sqrt(lambda))+1e-10);
M=struct('bin',bin,'freq_MHz',f(bin),'W',W,'H',H,'regA',regA,...
    'lambda',lambda,'fs_Hz',fs,'nfft',n,'slope_dB_MHz',-0.75,'edges_MHz',[2 5 36 42]);
end

function x=invertSlope(raw,M)
% Batched one-dimensional FFT along fast time. No mixing between A-lines.
[nl,nt]=size(raw); assert(M.nfft>=2*nt);
x=zeros(size(raw));
for a=1:100:nl
    rows=a:min(a+99,nl);
    Y=fft(raw(rows,:),M.nfft,2);
    v=ifft(Y.*M.regA,[],2,'symmetric'); x(rows,:)=v(:,1:nt);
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

function s=sidelobes(y,i,dz)
% Axial sidelobes on the fixed A-line. Find the first valley on each
% side at or below half height. Include valleys in the main-lobe energy.
% Use identical outer limits (+/-0.4 mm) and keep a fixed tail metric.
m=round(0.4/dz); t=round(0.2/dz);
s=struct('PSL_dB',NaN,'ISLR_dB',NaN,'PSLoffset_um',NaN,...
    'LeftMin_um',NaN,'RightMin_um',NaN,'FixedTail_dB',NaN,...
    'PSLleft_dB',NaN,'PSLright_dB',NaN,'BoundaryPeak',false,'Resolved',false);
if i<=m || i+m>numel(y) || y(i)<=0, return; end
d=(-m:m).'; a=y(i+d)/y(i);
s.FixedTail_dB=10*log10(sum(a(abs(d)>t).^2)/sum(a(abs(d)<=t).^2));
lo=find(a(2:end-1)<=a(1:end-2) & a(2:end-1)<a(3:end) & a(2:end-1)<=.5)+1;
left=max(lo(d(lo)<0)); right=min(lo(d(lo)>0));
if isempty(left) || isempty(right), return; end
side=d<d(left) | d>d(right);
s.LeftMin_um=d(left)*1000*dz; s.RightMin_um=d(right)*1000*dz;
s.PSLleft_dB=20*log10(max(a(1:left-1))); s.PSLright_dB=20*log10(max(a(right+1:end)));
b=a; b(~side)=-Inf; [ps,ix]=max(b);
s.PSL_dB=20*log10(ps); s.PSLoffset_um=d(ix)*1000*dz;
s.ISLR_dB=10*log10(sum(a(side).^2)/sum(a(~side).^2));
s.Resolved=true; s.BoundaryPeak=abs(d(ix))==m;
end

function U=pairedStatistics(T,methods,focus)
% Pair at identical frames and A-lines, with all differences test minus base.
U=table;
pairs=nchoosek(1:numel(methods),2);
for q=1:size(pairs,1)
    B=T(T.Method==methods(pairs(q,1)),:); A=T(T.Method==methods(pairs(q,2)),:);
    assert(isequal(B.Frame,A.Frame) && isequal(B.FixedLine,A.FixedLine));
    for group=["All","Usable","Shallow","Deep","Clipped","Sampled"]
        keep=isfinite(A.FixedAxial_um) & isfinite(B.FixedAxial_um);
        if group=="Clipped"
            keep=keep & A.Clipped & B.Clipped;
        elseif group~="All"
            keep=keep & A.Clean & B.Clean;
        end
        if group=="Sampled", keep=keep & ~A.UnderTwo & ~B.UnderTwo; end
        if group=="Shallow", keep=keep & A.Depth_mm<focus; end
        if group=="Deep", keep=keep & A.Depth_mm>=focus; end
        if ~any(keep), continue; end
        a=A(keep,:); b=B(keep,:);
        s=struct('Base',b.Method(1),'Test',a.Method(1),'Group',group,'N',height(a));
        s.BaseAxial_um=median(b.FixedAxial_um); s.TestAxial_um=median(a.FixedAxial_um);
        s.DeltaAxial_um=median(a.FixedAxial_um-b.FixedAxial_um);
        s.Reduction_pct=median(100*(1-a.FixedAxial_um./b.FixedAxial_um));
        s.Narrower=nnz(a.FixedAxial_um<b.FixedAxial_um);
        s.DeltaLateral_um=median(a.Lateral_um-b.Lateral_um,'omitnan');
        s.LateralReduction_pct=median(100*(1-a.Lateral_um./b.Lateral_um),'omitnan');
        s.NarrowerLateral=nnz(a.Lateral_um<b.Lateral_um);
        s.BothNarrower=nnz(a.FixedAxial_um<b.FixedAxial_um & a.Lateral_um<b.Lateral_um);
        s.DeltaOwnLine_um=median(a.Axial_um-b.Axial_um,'omitnan');
        s.NunderTwo=nnz(a.UnderTwo | b.UnderTwo);
        s.DeltaSNR_dB=median(a.SNR_dB-b.SNR_dB);
        s.DeltaContrast_dB=median(a.Contrast_dB-b.Contrast_dB);
        usable=a.Resolved & b.Resolved;
        s.SNRbetter=nnz(a.SNR_dB>b.SNR_dB);
        s.ContrastBetter=nnz(a.Contrast_dB>b.Contrast_dB);
        s.PSL_pairs=nnz(usable);
        s.DeltaPSL_dB=median(a.PSL_dB(usable)-b.PSL_dB(usable),'omitnan');
        s.PSL_boundary=nnz(usable & (a.BoundaryPeak | b.BoundaryPeak));
        U=[U;struct2table(s)]; %#ok<AGROW>
    end
end
end

function U=summaryFour(T,methods,focus)
U=table;
for group=["All","Usable","Shallow","Deep","Clipped"]
 for j=1:numel(methods)
    A=T(T.Method==methods(j),:);
    if group=="Clipped", A=A(A.Clipped,:); elseif group~="All", A=A(A.Clean,:); end
    if group=="Shallow", A=A(A.Depth_mm<focus,:); end
    if group=="Deep", A=A(A.Depth_mm>=focus,:); end
    if isempty(A), continue; end
    s=struct('Group',group,'Method',methods(j),'Upper_MHz',A.Upper_MHz(1),'N',height(A));
    for field=["FixedAxial_um","Axial_um","Lateral_um","SNR_dB","Contrast_dB","PSL_dB","ISLR_dB","FitR2"]
        s.(field)=median(A.(field),'omitnan');
    end
    s.Nfixed=nnz(isfinite(A.FixedAxial_um)); s.NunderTwo=nnz(A.UnderTwo);
    s.Nsidelobe=nnz(A.Resolved); s.Nedge=nnz(A.FixedEdge|A.PeakOnEdge);
    s.Nconverged=nnz(A.Converged); s.NlineShift=nnz(A.FixedLine~=A.PeakLine);
    U=[U;struct2table(s)]; %#ok<AGROW>
 end
end
end
