function [R,out]=wire_PA_equalization(opt)
% Matched Peak50-CF comparisons for 112221PAUS.bin, frames 50:10:300.
% [R,out]=wire_PA_equalization; % rerun with the original Taylor_SAFT files
% [R,out]=wire_PA_equalization(DataFile="D:\data\112221PAUS.bin");
% Requires Signal Processing and Curve Fitting Toolboxes. The output is a
% new timestamped folder. No acquisition or calibration files are changed.
% To review saved results without the recording use plot_wire_PA instead.
arguments
    opt.Frames (1,:) double {mustBePositive,mustBeInteger}=50:10:300
    opt.Repo (1,1) string="C:\Users\Admin\OneDrive - Washington University in St. Louis\MATLAB codes\SAFT\20231107SAFT\Taylor_SAFT"
    opt.DataFile (1,1) string=""
    opt.OutputRoot (1,1) string=""
    opt.Plot (1,1) logical=true
end
here=fileparts(mfilename('fullpath'));
if strlength(opt.OutputRoot)==0, opt.OutputRoot=fullfile(here,'wire_runs'); end

root=fullfile(opt.Repo,'wire_phantom_linear');
src=fullfile(root,'envelope_gain','20261224_172740_720');
S=load(fullfile(src,'source_settings.mat'),'cfg','peak50');
c=S.cfg;
if strlength(opt.DataFile)>0, c.inputFile=opt.DataFile; end
c.Frames=opt.Frames; c.displayRange_dB=50;
bands=[5 20;5 20;5 20;5 25;5 25;5 25];
c.passband_Hz=bands*1e6; c.filterOrder=260;
assert(isfile(c.inputFile),'Cannot find the recorded wire acquisition.');
G=load(fullfile(src,'calibration.mat'),'C','valid','methods');
roi=readtable(fullfile(src,'paired_amplitudes.csv'),'VariableNamingRule','preserve');
Q=load(fullfile(opt.Repo,'SAFT_param_peak50.mat'),'SAFT_param'); p=Q.SAFT_param;
assert(isequaln(p.N_saft,S.peak50.N_saft) && isequaln(p.time_delay,S.peak50.time_delay));
kernel=zeros(6,c.filterOrder+1);
for j=1:6
    edge=bands(j,:)/(c.fs_Hz/2e6);
    kernel(j,:)=fir2(c.filterOrder,[0 edge(1) edge(1) edge(2) edge(2) 1],[0 0 1 1 0 0]);
end
F=load(fullfile(opt.Repo,'PA_filter.mat'),'filter');
baseline=fir2(F.filter.n,F.filter.f,F.filter.m);
assert(numel(baseline)==261 && max(abs(baseline(:).'-kernel(1,:)))<1e-10,...
    'The reference PA_filter.mat must match the 5-20 MHz order-260 FIR.');
valid=double(G.valid(:).'); z=valid*c.dz_mm;
assert(c.fs_Hz==180e6 && c.lines==1000 && c.depthSamples==2500 && ...
    isequal(valid,double(c.validDepth(:).')) && isequal(valid,p.Nsz+1:p.Nez-1));
gainCF=double(G.C.gain(:,string(G.methods)=="Peak50_CF")).';
assert(numel(gainCF)==numel(valid));
frames=opt.Frames(:); n=numel(frames);
[ok,ix]=ismember(frames,roi.Frame);
assert(n>0 && all(ok) && numel(unique(frames))==n,'Use distinct frames from 50:300.');
roi=roi(ix,:);
M=makeInverse(c.fs_Hz,8192,0.005);
methods=["Plain20","Window20","Inverse20","Plain25","Window25","Inverse25"];
labels=["Plain","Window only","Inverse A","Plain","Window only","Inverse A"];
c.methodNames=methods; c.beamformer='Plain, window or inverse A + Peak50 SAFT-CF + final FIR + Hilbert envelope + stored depth gain';
nm=numel(methods); nv=numel(valid);
out=fullfile(opt.OutputRoot,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out);
copyfile([mfilename('fullpath') '.m'],fullfile(out,'wire_PA_equalization.m.txt'));
fprintf('Output folder %s\n',out);
offsets=(-c.roiHalfWidth:c.roiHalfWidth).'; ds=-c.roiHalfDepth:c.roiHalfDepth;
R=struct('options',opt,'frame',frames,'methods',methods,'labels',labels,'valid',valid, ...
    'z_mm',z,'sampleDepth_mm',(1:c.depthSamples)*c.dz_mm,'gainCF',gainCF,'bands_MHz',bands,...
    'peak50',p,'kernel',kernel,'model',M,'cfg',c,'offsets',offsets,'ds',ds);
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
    % One source frame, three input masks, two matched FIR bandwidths.
    env=zeros(c.lines,nv,nm,'single');
    for branch=1:3
        if branch==1
            x=raw;
        elseif branch==2
            tap=M; tap.regA=M.W;
            x=invertEachLine(raw,tap);
        else
            x=invertEachLine(raw,M);
        end
        rf=zeros(c.lines,c.depthSamples);
        rf(:,valid)=saftCF(x,p,valid);
        for j=branch:3:nm
            y=conv2(rf,kernel(j,:),'same');
            full=abs(hilbert(y.')).';
            e=full(:,valid).*gainCF;
            assert(all(isfinite(e),'all') && max(e,[],'all')>0);
            env(:,:,j)=single(e);
            R.maxEnv(k,j)=max(e,[],'all');
            [r,patch,pr,curve,tr]=measureAxialWire(e,k,j,R);
            R.roi(:,:,k,j)=single(patch); R.axial(:,k,j)=single(tr);
            R.profile(:,k,j)=pr; R.gauss(:,k,j)=curve;
            r.Upper_MHz=bands(j,2);
            storeRows{k,j}=r;
        end
    end
    % Freeze the lateral location at the plain 5-20 MHz peak. Track
    % the depth maximum inside the same wire ROI for every passband.
    refLine=storeRows{k,1}.PeakLine;
    cols=find(abs(valid-sample)<=c.roiHalfDepth);
    for j=1:nm
        y=double(env(refLine,:,j)).';
        [~,idx]=max(y(cols)); iz=cols(idx);
        R.fixedAxial(:,k,j)=single(y);
        storeRows{k,j}.FixedLine=refLine;
        storeRows{k,j}.FixedSample=valid(iz);
        storeRows{k,j}.FixedAxial_um=axialWidth(y,iz,c.dz_mm);
        storeRows{k,j}.FixedEdge=ismember(iz,cols([1 end]));
        metrics=sidelobes(y,iz,c.dz_mm);
        names=fieldnames(metrics);
        for h=1:numel(names)
            name=names{h}; storeRows{k,j}.(name)=metrics.(name);
        end
        storeRows{k,j}.DeltaPeakSamples=valid(iz)-storeRows{k,1}.FixedSample;
    end
    fprintf('%2d/%d frame %3d %.2f mm    FWHM (um) %s\n',k,n,f,R.depth_mm(k),...
        mat2str(cellfun(@(r)r.FixedAxial_um,storeRows(k,:)),5));
end
clear finish
T=struct2table(vertcat(storeRows{:}));
R.globalPeak=max(R.maxEnv,[],'all'); R.measurements=T;
R.pairs=pairedStatistics(T,methods,c.focalDepth_mm);
save(fullfile(out,'wire_results.mat'),'R','-v7.3');
writetable(T,fullfile(out,'wire_measurements.csv'));
writetable(R.pairs,fullfile(out,'wire_paired.csv'));
disp(R.pairs(R.pairs.Group=="Usable",{'Base','Test','N','DeltaAxial_um','Reduction_pct','Narrower'}));
if opt.Plot, plot_wire_PA(out); end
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
M=struct('freq_MHz',f(bin),'bin',bin,'H',H,'W',W,'regA',regA,...
    'lambda',lambda,'fs_Hz',fs,'nfft',n,'slope_dB_MHz',-0.75,'edges_MHz',[2 5 36 42]);
end

function x=invertEachLine(raw,M)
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
pairs=[1 2; 2 3; 1 3; 4 5; 5 6; 4 6; 1 4; 1 6; 3 6];
for q=1:size(pairs,1)
    B=T(T.Method==methods(pairs(q,1)),:); A=T(T.Method==methods(pairs(q,2)),:);
    assert(isequal(B.Frame,A.Frame) && isequal(B.FixedLine,A.FixedLine));
    for group=["Usable","Shallow","Deep"]
        keep=A.Clean & B.Clean & isfinite(A.FixedAxial_um) & isfinite(B.FixedAxial_um);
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
        s.NunderTwo=nnz(a.UnderTwo | b.UnderTwo);
        s.DeltaSNR_dB=median(a.SNR_dB-b.SNR_dB);
        s.DeltaContrast_dB=median(a.Contrast_dB-b.Contrast_dB);
        usable=a.Resolved & b.Resolved;
        s.PSL_pairs=nnz(usable);
        s.DeltaPSL_dB=median(a.PSL_dB(usable)-b.PSL_dB(usable),'omitnan');
        s.PSL_boundary=nnz(usable & (a.BoundaryPeak | b.BoundaryPeak));
        U=[U;struct2table(s)]; %#ok<AGROW>
    end
end
end
