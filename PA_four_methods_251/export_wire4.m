function export_wire4(R,folder)
% Offline comparison of the four matched 5-25 MHz reconstructions.
% export_wire4(R,folder) writes browse_wire.html next to wire_results.mat.
% The HTML images are display copies. Use R.image for linear measurements.
if nargin<2, folder=fullfile(fileparts(mfilename('fullpath')),'results'); end
here=fileparts(mfilename('fullpath'));
T=R.measurements; n=numel(R.frame);
assert(isequal(string(R.methods(:)),["Conventional25";"GeometricCF25";"Peak50CF25";"Slope25"]));
assert(height(T)==4*n && isequal(reshape(T.Frame,n,4),repmat(R.frame(:),1,4)));
P=struct; P.n=n; P.frame=R.frame(:).'; P.depth=R.depth_mm(:).';
P.clip=R.clip(:).'; P.crop=R.crop(:).'; P.clipLines=R.clipLines(:).';
P.pitch=R.pitch_mm(:).'; P.dz=R.cfg.dz_mm; P.focus=R.cfg.focalDepth_mm;
P.rows=numel(R.imageDepth); P.cols=numel(R.imageOffsets);
P.lambda=R.model.lambda; P.slope=R.model.slope_dB_MHz;
P.line=T.FixedLine(1:n).'; P.dx=P.line-R.centerLine(:).';
P.dy=T.FixedSample(2*n+(1:n)).'-R.centerSample(:).';
P.ref=max(R.maxEnv,[],2).'; P.maxRef=R.globalPeak;
assert(all(P.ref>0 & isfinite(P.ref)) && numel(R.image)==P.cols*P.rows*4*n);
for name=["FixedAxial_um","Lateral_um","SNR_dB","Contrast_dB","UnderTwo","WidthLines"]
    P.(name)=reshape(T.(name),n,4);
end
% Serialize one frame at a time to keep peak memory low for the full scan.
src=fopen(fullfile(here,'wire4_template.html'),'r'); assert(src>=0);
template=native2unicode(fread(src,Inf,'*uint8').','UTF-8'); fclose(src);
parts=split(string(template),"__PA_IMAGES__"); assert(numel(parts)==2);
prefix=strrep(char(parts(1)),'__PA_METADATA__',jsonencode(P));
fid=fopen(fullfile(folder,'browse_wire.html'),'w','n','UTF-8'); assert(fid>=0);
finish=onCleanup(@()fclose(fid));
fprintf(fid,'%s',prefix);
for k=1:n
    % Zero is reserved for missing samples. Values 1:255 span -84 to 0 dB.
    y=R.image(:,:,k,:); db=20*log10(max(y/P.ref(k),1e-9));
    q=uint8(1+round(254*min(1,max(0,1+db/84)))); q(~isfinite(y))=0;
    if k>1, fprintf(fid,','); end
    fprintf(fid,'"%s"',matlab.net.base64encode(q(:)));
end
fprintf(fid,'%s',char(parts(2)));
end