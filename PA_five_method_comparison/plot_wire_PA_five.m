function plot_wire_PA_five(folder)
% Replot from wire_results.mat. No original binary is required.
% plot_wire_PA_five;   % delivered run
% plot_wire_PA_five(out); % a new run from run_wire_PA_five
here=fileparts(mfilename('fullpath'));
if nargin<1, folder=fullfile(here,'results'); end
Q=load(fullfile(folder,'wire_results.mat'),'R'); R=Q.R; T=R.measurements;
n=numel(R.frame); keep=R.clean(:);
C=[.38 .43 .50; .41 .27 .68; .02 .43 .67; .00 .52 .39; .86 .31 .05];
fig=newFig(1300,480); L=tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');
title(L,'Receive models and the gain applied to each A-line','FontSize',17);
subtitle(L,sprintf('Gaussian centered at %.1f MHz   /   standard deviation %.3f MHz   /   regularization %.4f',...
    R.model.center_MHz,R.model.sigma_MHz,R.model.lambda),'FontSize',12);
i=R.model.bin; u=R.model.freq_MHz;
for a=1:2
    ax=nexttile(L); hold(ax,'on');
    if a==1
        y=20*log10([R.model.H(i); R.model.Hgauss(i)]);
        title(ax,'Assumed magnitude response'); ylabel(ax,'Magnitude (dB)');
    else
        y=[R.model.regA(i); R.model.regG(i)];
        title(ax,'Regularized inverse with the same taper'); ylabel(ax,'Amplitude multiplier');
        yline(ax,1,':','HandleVisibility','off');
    end
    for b=1:2
        plot(ax,u,y(b,:),'LineWidth',2.6,'Color',C(3+b,:));
    end
    xlim(ax,[2 42]); xlabel(ax,'Frequency (MHz)'); style(ax);
    legend(ax,{'Empirical slope','Gaussian'},'Box','off','Location','southoutside','Orientation','horizontal');
end
saveFig(fig,folder,'frequency_models.png');
if ~any(keep), warning('No unclipped full ROIs. All metrics are retained.'); end
for high=[20 25]
    base=5*(high==25); jj=base+(1:5);
    if any(keep)
        depthPlot(R,T,C,jj,high,keep,folder,false);
    end
    depthPlot(R,T,C,jj,high,true(n,1),folder,true);
    % Same illustrative frames, one before focus and one beyond focus.
    ids=find(keep); if isempty(ids), ids=(1:n).'; end
    [~,a]=min(abs(R.frame(ids)-270)); [~,b]=min(abs(R.frame(ids)-80));
    ix=unique(ids([a b]),'stable');
    drawImages(R,C,jj,high,ix,folder);
    drawProfiles(R,C,jj,high,ix,folder);
end
if isfile(fullfile(here,'wire_view_template.html'))
    makeViewer(R,here,folder);
end
end

function depthPlot(R,T,C,jj,high,keep,folder,allFrames)
fig=newFig(1500,890); L=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
if allFrames
    name='all_depth';tag=sprintf('All %d frames including clipped and incomplete ROIs',nnz(keep));
else
    name='depth'; tag=sprintf('%d unclipped frames with complete wire ROIs',nnz(keep));
end
title(L,sprintf('Wire phantom at 5-%d MHz    |    %s',high,tag),'FontSize',17);
subtitle(L,'Linear envelope before log compression    /    Hollow lateral markers indicate widths below two A-line intervals','FontSize',11.5);
names={'FixedAxial_um','Lateral_um','SNR_dB','Contrast_dB'};
labels={'Axial FWHM on one shared A-line','Lateral FWHM from Gaussian fit','Signal-to-noise ratio','Contrast'};
units={'Width (\mum)','Width (\mum, log scale)','SNR (dB)','Contrast (dB)'};
marks={'o','^','s','d','v'}; n=numel(R.frame); z=R.depth_mm(:);
ids=find(keep); [d,o]=sort(z(ids)); ids=ids(o);
under=reshape(T.UnderTwo,n,[]);
for p=1:4
    ax=nexttile(L); hold(ax,'on');
    data=reshape(T.(names{p}),n,[]); handles=gobjects(1,5);
    if p==2, ax.YScale='log'; end
    for m=1:5
        x=d; y=data(ids,jj(m)); u=under(ids,jj(m)); filled=true(size(x));
        if p==2, filled=~u; end
        for split=fliplr(find(diff(d)>1.5).')
            x=[x(1:split);NaN;x(split+1:end)];
            y=[y(1:split);NaN;y(split+1:end)];
        end
        handles(m)=plot(ax,x,y,'Marker',marks{m},'MarkerSize',6,'LineWidth',1.75,...
            'Color',C(m,:),'MarkerFaceColor','white');
        plot(ax,d(filled),data(ids(filled),jj(m)),marks{m},'MarkerSize',5.6,'Color',C(m,:),...
            'MarkerFaceColor',C(m,:),'HandleVisibility','off');
    end
    if min(d)<15 && max(d)>15
        xline(ax,15,':','15 mm focus','LabelVerticalAlignment','middle','HandleVisibility','off','Color',[.5 .53 .56]);
    end
    xlim(ax,[min(d)-.45,max(d)+.45]); title(ax,labels{p}); style(ax);
    if p==2, yticks(ax,[50 100 200 300 500 1000 2000 3000 5000]); end
    ylabel(ax,units{p}); xlabel(ax,'Wire depth from transducer (mm)');
    if p==1
        lg=legend(ax,handles,R.labels,'Box','off','Orientation','horizontal','FontSize',11);
        lg.Layout.Tile='south';
    end
end
saveFig(fig,folder,sprintf('%s_5_%dMHz.png',name,high));
end

function drawImages(R,C,jj,high,ix,folder)
fig=newFig(1740,150+340*numel(ix));
L=tiledlayout(fig,numel(ix),5,'Padding','compact','TileSpacing','compact');
title(L,sprintf('Wire reconstructions    |    5-%d MHz',high),'FontSize',18);
subtitle(L,'Shared 5-20 MHz Peak50-CF center    /    One 50 dB scale per frame across all five methods and both bands','FontSize',11.5);
for row=1:numel(ix)
    k=ix(row); ref=max(R.maxEnv(k,:));
    fixed=k+2*numel(R.frame);
    dx=R.measurements.FixedLine(fixed)-R.centerLine(k);
    dz=R.measurements.FixedSample(fixed)-R.centerSample(k);
    for m=1:5
        ax=nexttile(L); v=double(R.image(:,:,k,jj(m))).';
        db=20*log10(max(v/ref,1e-9)); db(~isfinite(v))=-75;
        imagesc(ax,(R.imageOffsets-dx)*R.pitch_mm(k),(R.imageDepth-dz)*R.cfg.dz_mm,db,[-50 0]);
        colormap(ax,hot(256)); axis(ax,'image'); xlim(ax,[-1.35 1.35]); ylim(ax,[-1.35 1.35]);
        xticks(ax,-1:1); yticks(ax,-1:1); ax.FontSize=10; ax.TickDir='out';
        if row==1, title(ax,R.labels(m),'FontSize',12,'Color',C(m,:)); end
        if m==1, ylabel(ax,{sprintf('Frame %d  /  %.2f mm',R.frame(k),R.depth_mm(k)),'Axial offset (mm)'}); else, ax.YTickLabel=[]; end
        if row==numel(ix), xlabel(ax,'Lateral offset (mm)'); end
    end
end
cb=colorbar(ax); cb.Layout.Tile='east'; cb.Label.String='Amplitude (dB)';
saveFig(fig,folder,sprintf('images_5_%dMHz.png',high));
end

function drawProfiles(R,C,jj,high,ix,folder)
fig=newFig(1430,160+355*numel(ix)); L=tiledlayout(fig,numel(ix),2,'Padding','compact','TileSpacing','compact');
title(L,sprintf('Linear envelope profiles    |    5-%d MHz',high),'FontSize',18);
subtitle(L,'Each profile divided by its own peak    /    Offsets from the 5-20 MHz Peak50-CF peak    /    Dashed line marks half height','FontSize',11.5);
for row=1:numel(ix)
    k=ix(row); ref=R.measurements.FixedSample(k+2*numel(R.frame));
    for col=1:2
        ax=nexttile(L); hold(ax,'on');
        yline(ax,.5,'--','Color',[.56 .6 .64],'HandleVisibility','off');
        for m=1:5
            j=jj(m);
            if col==1
                x=(R.valid(:)-ref)*1000*R.cfg.dz_mm; y=double(R.fixedAxial(:,k,j));
                peak=R.measurements.FixedSample(k+(j-1)*numel(R.frame)); y=y/y(R.valid==peak);
            else
                x=(R.offsets-(R.measurements.FixedLine(k)-R.centerLine(k)))*R.pitch_mm(k)*1000; y=R.profile(:,k,j); y=y/max(y);
            end
            h(m)=plot(ax,x,y,'Color',C(m,:),'LineWidth',1.8); %#ok<AGROW>
        end
        if col==1
            xlim(ax,[-250 250]); xlabel(ax,'Axial offset (\mum)'); tag='Axial';
            ylabel(ax,'Relative amplitude');
        else
            xlim(ax,[-1500 1500]); xlabel(ax,'Lateral offset (\mum)'); tag='Lateral projection';
        end
        title(ax,sprintf('%s   /   Frame %d at %.2f mm',tag,R.frame(k),R.depth_mm(k)));
        ylim(ax,[0 1.07]); style(ax);
        if col==1 && row==1
            lg=legend(ax,h,R.labels,'Box','off','Orientation','horizontal','FontSize',11); lg.Layout.Tile='south';
        end
    end
end
saveFig(fig,folder,sprintf('profiles_5_%dMHz.png',high));
end
function F=newFig(w,h)
F=figure('Visible','off','Color','white','Position',[25 35 w h],...
    'DefaultAxesFontName','Arial','DefaultTextFontName','Arial');
end
function style(ax)
set(ax,'TickDir','out','Box','off','FontSize',11,'YGrid','on','GridAlpha',.13);
end
function saveFig(F,folder,name)
exportgraphics(F,fullfile(folder,name),'Resolution',123,'BackgroundColor','white');
close(F);
end

function makeViewer(R,here,folder)
% Display-only 8-bit quantization over 84 dB. All scientific data stay
% linear in wire_results.mat. The HTML uses no CDN or patient data.
T=R.measurements; n=numel(R.frame); P=struct;
P.names=cellstr(R.labels); P.n=n;
P.frame=R.frame(:).'; P.depth=R.depth_mm(:).'; P.pitch=R.pitch_mm(:).';
P.clip=R.clip(:).'; P.crop=R.crop(:).'; P.dz=R.cfg.dz_mm;
P.rows=numel(R.imageDepth); P.cols=numel(R.imageOffsets);
P.center=R.model.center_MHz; P.sigma=R.model.sigma_MHz; P.lambda=R.model.lambda;
P.dx=T.FixedLine(1:n).'-R.centerLine(:).';
P.dy=T.FixedSample(2*n+(1:n)).'-R.centerSample(:).';
P.ref=max(R.maxEnv,[],2).'; P.maxRef=R.globalPeak; P.a=cell(1,n);
for k=1:n
    y=R.image(:,:,k,:); db=20*log10(max(y/P.ref(k),1e-9));
    q=uint8(1+round(254*min(1,max(0,1+db/84)))); q(~isfinite(y))=0;
    P.a{k}=matlab.net.base64encode(q(:));
end
for name=["FixedAxial_um","Lateral_um","SNR_dB","Contrast_dB","PSL_dB","UnderTwo","FixedLine"]
    P.(name)=reshape(T.(name),n,10);
end
template=fileread(fullfile(here,'wire_view_template.html'));
doc=strrep(template,'__PA_PAYLOAD__',jsonencode(P));
fid=fopen(fullfile(folder,'browse_wire.html'),'w','n','UTF-8'); assert(fid>=0);
finish=onCleanup(@()fclose(fid)); fprintf(fid,'%s',doc);
end
