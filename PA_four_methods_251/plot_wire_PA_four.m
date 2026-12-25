function plot_wire_PA_four(folder)
% Reproduce all figures and frame viewer without reading the original RF.
% plot_wire_PA_four;          % packaged results
% plot_wire_PA_four(out);     % a fresh run from run_wire_PA_four
if nargin<1, folder=fullfile(fileparts(mfilename('fullpath')),'results'); end
Q=load(fullfile(folder,'wire_results.mat'),'R'); R=Q.R; T=R.measurements;
n=numel(R.frame); keep=R.clean(:); z=R.depth_mm(:);
assert(isequal(R.methods,["Conventional25","GeometricCF25","Peak50CF25","Slope25"]));
assert(isequal(T.Frame,repmat(R.frame,4,1)) && height(T)==4*n);
R.labels=["Conventional","Geometric SAFT-CF","Peak50-CF","Inverse + Peak50-CF"];
C=[.34 .38 .46; .53 .29 .71; .025 .41 .72; .82 .27 .04];
fields={'FixedAxial_um','Lateral_um','SNR_dB','Contrast_dB'};
delta=table(R.frame,z,keep,R.clip,R.crop,R.clipLines,R.clipSamples,...
    'VariableNames',{'Frame','Depth_mm','Clean','Clipped','Cropped','ClippedLines','ClippedSamples'});
v=zeros(n,4,4);
for h=1:4
    v(:,:,h)=reshape(T.(fields{h}),n,4);
    delta.(['Delta_' fields{h}])=v(:,4,h)-v(:,3,h);
end
under=reshape(T.UnderTwo,n,[]);
delta.UnderTwoEither=any(under(:,3:4),2);
delta.AxialReduction_pct=100*(1-v(:,4,1)./v(:,3,1));
delta.LateralReduction_pct=100*(1-v(:,4,2)./v(:,3,2));
writetable(sortrows(delta,{'Depth_mm','Frame'}),fullfile(folder,'inverse_vs_Peak50.csv'));
% Depth bins have fixed physical boundaries. Do not interpolate across the gap.
step=.5; bins=(floor(min(z)/step):floor(max(z)/step)).'; centers=(bins+.5)*step;
indices=floor(z/step);
stats=table; bb=nan(numel(bins),4,4,2); paired=nan(numel(bins),4);
for k=1:numel(bins)
    bin=indices==bins(k);
    clean=bin & keep;
    for g=1:2
        mask=bin; tag="All"; if g==2, mask=clean; tag="Usable"; end
        if ~any(mask), continue; end
        bb(k,:,:,g)=median(v(mask,:,:),1,'omitnan');
        for j=1:4
            s=struct('Group',tag,'Method',R.methods(j),'Lower_mm',bins(k)*step,...
              'Upper_mm',(bins(k)+1)*step,'N',nnz(mask),'Nclipped',nnz(mask & R.clip),...
              'Ncropped',nnz(mask & R.crop),'NunderTwo',nnz(under(mask,j)));
            for h=1:4, s.(fields{h})=bb(k,j,h,g); end
            stats=[stats;struct2table(s)]; %#ok<AGROW>
        end
    end
    if any(clean)
        paired(k,:)=reshape(median(v(clean,4,:)-v(clean,3,:),1,'omitnan'),1,4);
    end
end
writetable(stats,fullfile(folder,'depth_bins.csv'));
L={'Axial FWHM','Lateral FWHM','Signal-to-noise ratio','Contrast'};
U={'Width (\mum)','Width (\mum, log scale)','SNR (dB)','Contrast (dB)'};
for g=1:2
    if g==1
        mask=true(n,1); name='all_depth_5_25MHz.png';
        ttl=sprintf('All %d wire frames at 5–25 MHz',n);
        hint=sprintf('%d frames with RF clipping and %d with an incomplete ROI are included. Light crosses mark these measurements.',nnz(R.clip),nnz(R.crop));
    else
        if ~any(keep), continue; end
        mask=keep; name='depth_5_25MHz.png';
        ttl=sprintf('Unclipped wire measurements at 5–25 MHz   |   %d complete frames',nnz(keep));
        hint='Hollow lateral markers span fewer than two A-line intervals. Gaps indicate unsampled or excluded depths.';
    end
    fig=newFig(1440,900); lay=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
    title(lay,ttl,'FontSize',18); subtitle(lay,['Lines show medians in 0.5 mm bins.  ' hint],'FontSize',11.5);
    for h=1:4
        ax=nexttile(lay); hold(ax,'on'); leg=gobjects(1,4);
        if h==2, ax.YScale='log'; end
        for j=1:4
            flag=mask & ~keep; y=v(:,j,h); solid=keep; hollow=false(n,1);
            if h==2 && g==2, hollow=solid & under(:,j); solid=solid & ~hollow; end
            plot(ax,z(flag),y(flag),'x','MarkerSize',4,'Color',.65*C(j,:)+.35,'HandleVisibility','off');
            plot(ax,z(solid),y(solid),'.','MarkerSize',7,'Color',.60*C(j,:)+.40,'HandleVisibility','off');
            plot(ax,z(hollow),y(hollow),'o','MarkerSize',3.6,'Color',.72*C(j,:)+.28,'HandleVisibility','off');
        end
        for j=1:4
            leg(j)=plot(ax,centers,bb(:,j,h,g),'-o','MarkerSize',4,'LineWidth',2.1,...
                 'Color',C(j,:),'MarkerFaceColor',C(j,:));
        end
        style(ax); title(ax,L{h},'FontSize',14); ylabel(ax,U{h}); formatDepth(ax,z,R.cfg.focalDepth_mm);
        if h==2, yticks(ax,[30 50 75 100 150 200 300 500 1000 2000 3000 5000 8000]); end
        if h==1
            lg=legend(ax,leg,R.labels,'Location','southoutside','Box','off','Orientation','horizontal','FontSize',12);
            lg.Layout.Tile='south';
        end
    end
    saveFig(fig,folder,name);
end
if any(keep)
    fig=newFig(1330,780); lay=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
    title(lay,'What changes when the inverse is added to Peak50-CF?','FontSize',17);
    subtitle(lay,'Inverse minus plain Peak50-CF at 5–25 MHz.  Dots show paired frames.  Lines show 0.5 mm bin medians.','FontSize',12);
    for h=1:4
        ax=nexttile(lay); hold(ax,'on');
        y=v(:,4,h)-v(:,3,h);
        yline(ax,0,'-','Color',[.19 .25 .3],'LineWidth',1,'HandleVisibility','off');
        plot(ax,z(keep),y(keep),'.','MarkerSize',11,'Color',.45*C(3,:)+.55);
        plot(ax,centers,paired(:,h),'-o','MarkerSize',4,'LineWidth',2.4,'Color',C(3,:),'MarkerFaceColor',C(3,:));
        if h<=2, dir='negative is narrower'; unit='Change (\mum)'; else, dir='positive is higher'; unit='Change (dB)'; end
        title(ax,[L{h} '   /   ' dir],'FontSize',13);
        style(ax); ylabel(ax,unit); formatDepth(ax,z,R.cfg.focalDepth_mm);
    end
    saveFig(fig,folder,'paired_by_depth.png');
end
ids=find(keep); if isempty(ids), ids=(1:n).'; end
[~,a]=min(abs(R.frame(ids)-270)); [~,b]=min(abs(R.frame(ids)-80));
ix=unique(ids([a b]),'stable');
drawImages(R,C,1:4,25,ix,folder);
drawProfiles(R,C,1:4,25,ix,folder);
export_wire4(R,folder);
end

function formatDepth(ax,z,focus)
xlim(ax,[floor(2*min(z))/2-.35 ceil(2*max(z))/2+.35]);
if min(z)<focus && max(z)>focus
    xline(ax,focus,':','15 mm focus','LabelVerticalAlignment','middle','HandleVisibility','off','Color',[.34 .4 .45]);
end
xlabel(ax,'Wire depth (mm)');
end

function drawImages(R,C,jj,high,ix,folder)
fig=newFig(1450,150+340*numel(ix));
L=tiledlayout(fig,numel(ix),4,'Padding','compact','TileSpacing','compact');
title(L,sprintf('Wire reconstructions    |    5-%d MHz',high),'FontSize',18);
subtitle(L,'Shared 5-25 MHz Peak50-CF center    /    One 50 dB scale per frame across all four methods','FontSize',11.5);
for row=1:numel(ix)
    k=ix(row); ref=max(R.maxEnv(k,:));
    fixed=k+2*numel(R.frame);
    dx=R.measurements.FixedLine(fixed)-R.centerLine(k);
    dz=R.measurements.FixedSample(fixed)-R.centerSample(k);
    for m=1:4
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
subtitle(L,'Each profile divided by its own peak    /    Offsets from the 5-25 MHz Peak50-CF peak    /    Dashed line marks half height','FontSize',11.5);
for row=1:numel(ix)
    k=ix(row); ref=R.measurements.FixedSample(k+2*numel(R.frame));
    for col=1:2
        ax=nexttile(L); hold(ax,'on');
        yline(ax,.5,'--','Color',[.56 .6 .64],'HandleVisibility','off');
        for m=1:4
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

