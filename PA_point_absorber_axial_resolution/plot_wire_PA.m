function plot_wire_PA(folder)
% Recreate the matched wire plots from the saved results. Requires base MATLAB.
% plot_wire_PA             % use the data delivered with the document
% plot_wire_PA(folder)     % plot a later run of wire_PA_equalization
if nargin==0, folder=fullfile(fileparts(mfilename('fullpath')),'wire_results'); end
D=load(fullfile(folder,'wire_results.mat'),'R'); R=D.R; T=R.measurements;
ok=R.clean(:); z=R.depth_mm(:); [ds,q]=sort(z); q=q(ok(q)); ds=z(q);
if isempty(q), warning('No usable frames in this run.'); return; end
C=[.06 .35 .61; .47 .49 .53; .83 .30 .08];
pats={'-o','--s','-d'}; names={'Peak50-CF','Window + Peak50-CF','Inverse A + Peak50-CF'};
X=reshape(T.FixedAxial_um,[],6);
visible='off'; if usejava('desktop'), visible='on'; end
F=figure('Color','white','Visible',visible,'Position',[20 30 1320 525]);
layout=tiledlayout(F,1,2,'Padding','compact','TileSpacing','compact');
title(layout,'Axial width on the same A-line','FontSize',18);
for b=1:2
    ax=nexttile(layout); hold(ax,'on');
    for j=1:3
        v=X(q,3*(b-1)+j); gap=find(diff(ds)>2);
        d=ds;
        for i=fliplr(gap(:).')
            d=[d(1:i);NaN;d(i+1:end)]; v=[v(1:i);NaN;v(i+1:end)]; %#ok<AGROW>
        end
        plot(ax,d,v,pats{j},'Color',C(j,:),'MarkerSize',6,'LineWidth',1.75,...
            'MarkerFaceColor','white','DisplayName',names{j});
    end
    xline(ax,R.cfg.focalDepth_mm,':','Focus','HandleVisibility','off','LabelVerticalAlignment','middle');
    title(ax,sprintf('5-%d MHz',R.bands_MHz(3*b,2)));
    xlabel(ax,'Wire depth (mm)'); ylabel(ax,'Axial FWHM (\mum)');
    xl=[min(ds)-.55 max(ds)+.55]; xlim(ax,xl);
    ylim(ax,[floor(min(X(ok,:),[],'all')/10)*10-3 ceil(max(X(ok,:),[],'all')/10)*10+3]);
    tidy(ax);
    if b==1
        lg=legend(ax,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',12);
        lg.Layout.Tile='south';
    end
end
exportgraphics(F,fullfile(folder,'wire_widths.png'),'Resolution',142,'BackgroundColor','white');
if strcmp(visible,'off'), close(F); end
% Compare fixed-line envelopes, preserving their original relative offsets.
examples=[270 80]; ids=find(ok);
if ~all(ismember(examples,R.frame(ok))), examples=R.frame([ids(1) ids(end)]); end
F=figure('Color','white','Visible',visible,'Position',[22 33 1320 510]);
layout=tiledlayout(F,1,2,'Padding','compact','TileSpacing','compact');
title(layout,'Axial profiles at 5-25 MHz','FontSize',18);
for k=1:2
    a=find(R.frame==examples(k)); ax=nexttile(layout); hold(ax,'on');
    ref=T.FixedSample(a+3*numel(z)); rel=(R.valid(:)-ref)*R.cfg.dz_mm*1e3;
    for j=1:3
        y=double(R.fixedAxial(:,a,j+3)); line=T.FixedLine(a);
        i=T.FixedSample(a+(j+2)*numel(z)); pk=y(R.valid==i);
        plot(ax,rel,y/pk,pats{j}(1:end-1),'Color',C(j,:),'LineWidth',2,...
            'DisplayName',sprintf('%s   %.1f \\mum',names{j},X(a,3+j)));
    end
    yline(ax,.5,':','HandleVisibility','off'); xlim(ax,[-235 235]); ylim(ax,[0 1.08]);
    xlabel(ax,'Offset from the unmodified Peak50-CF peak (\mum)');
    ylabel(ax,'Normalized Hilbert envelope');
    title(ax,sprintf('Frame %d    /    %.2f mm    /    A-line %d',R.frame(a),z(a),line));
    tidy(ax);
    legend(ax,'Box','off','Location','southoutside','FontSize',11);
end
exportgraphics(F,fullfile(folder,'wire_profiles.png'),'Resolution',142,'BackgroundColor','white');
if strcmp(visible,'off'), close(F); end
end
function tidy(ax)
set(ax,'TickDir','out','Box','off','FontName','Arial','FontSize',12,'YGrid','on','GridAlpha',.13);
end