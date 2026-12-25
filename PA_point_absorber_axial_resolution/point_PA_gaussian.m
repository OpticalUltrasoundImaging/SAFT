function S = point_PA_gaussian(fc_MHz,halfWidth_MHz,c)
% POINT_PA_GAUSSIAN  Instantaneous PA point source with and without spectral correction.
%   S = point_PA_gaussian;               % 25 MHz, nominal -3 dB at +/-8 MHz
%   S = point_PA_gaussian(25,8,1500);    % center, half-width, sound speed
%
% tau = t - R/c. The source pressure is B*delta'(tau), B=C/R.
% An all-pass receiver therefore gives a distribution, with no finite
% envelope FWHM. The normalized waveforms below use finite bandwidth.
% A real, even receiver has lobes at both +fc and -fc. The -3 dB point
% applies to the positive lobe alone. It is an illustrative assumption
% based on the 17-33 MHz -6 dB US pulse-echo bandwidth (Kou et al. 2024,
% Sec. 3.2, doi:10.1016/j.pacs.2024.100640). It is not a calibration.
% No attenuation, dispersion, aperture averaging, SAFT, CF or post-filter.
% Only base MATLAB is needed. The plotting mesh is a simulation time grid.
if nargin < 1 || isempty(fc_MHz), fc_MHz = 25; end
if nargin < 2 || isempty(halfWidth_MHz), halfWidth_MHz = 8; end
if nargin < 3 || isempty(c), c = 1500; end
validateattributes(fc_MHz,{'numeric'},{'scalar','positive','finite','real'});
validateattributes(halfWidth_MHz,{'numeric'},{'scalar','positive','finite','real'});
validateattributes(c,{'numeric'},{'scalar','positive','finite','real'});
out = fileparts(mfilename('fullpath'));
sigma = halfWidth_MHz / sqrt(2*log(10)*3/20);
S.fc_MHz = fc_MHz; S.sigma_MHz = sigma; S.c_m_s = c;
S.halfWidth_MHz = halfWidth_MHz; S.band_MHz = [2 42];
S.keys = {'flat','gaussian','flat_taper','gaussian_taper','gaussian_full','restored','restored_taper'};
S.formula = 'p(tau) = B dh(tau)/dtau. Unlimited flat H gives B delta''(tau).';
% The FFT evaluates the inverse Fourier integral on a dense time grid.
% Choose a positive frequency limit >10 SD above fc for the full Gaussian.
df = 0.02; N = 1000000;          % MHz, inverse transform length
dt = 1000/(df*N);                % ns
k = -round(130/dt):round(130/dt);
S.tau_ns = k(:)*dt; S.z_um = S.tau_ns*c/1000;
S.df_MHz = df; S.dt_ns = dt;
maxF = max(42,ceil(fc_MHz+10*sigma));
assert(maxF < N*df/2,'Increase the time-grid bandwidth.');
f = (0:round(maxF/df)).'*df; S.f_MHz = f;
g = exp(-0.5*((f-fc_MHz)/sigma).^2) + exp(-0.5*((f+fc_MHz)/sigma).^2);
g0 = 1 + exp(-2*(fc_MHz/sigma)^2); g = g/g0;
pass = f>=2 & f<=42;
W = zeros(size(f)); W(f>=5 & f<=36) = 1;
low = f>2 & f<5; high = f>36 & f<42;
W(low) = sin(pi*(f(low)-2)/6).^2;
W(high) = cos(pi*(f(high)-36)/12).^2;
% In this noise-free test ONLY, g is the known receiver transfer function.
% The wire experiment uses an empirical PA spectrum, not this Gaussian.
S.lambda = 0.005;
S.inverseGain = g./(g.^2+S.lambda);
restored = g.*S.inverseGain;
S.H = [double(pass),g.*pass,W,g.*W,g,restored.*pass,restored.*W];
% Inverse analytic signal z(tau) = 2 * integral_{f>0} i*2*pi*f*H(f)
% * exp(i*2*pi*f*tau) df, with B=1. Its real part is the signed RF.
% Its modulus is the exact linear Hilbert envelope up to quadrature error.
% Simpson weights include both endpoints of the relevant integration range.
S.rf = zeros(numel(k),7); S.env = S.rf; S.FWHM_ns = zeros(7,1);
for j = 1:7
    if j ~= 5, rows = find(pass); else, rows = (1:numel(f)).'; end
    assert(mod(numel(rows),2)==1);
    w = 2*ones(numel(rows),1); w(2:2:end-1) = 4; w([1 end]) = 1;
    omega = 2*pi*1e6*f(rows);
    a = omega.*S.H(rows,j).*w*(df*1e6/3);
    assert(sum(a)>0,'No response within the selected band.');
    spec = complex(zeros(N,1)); spec(rows) = 2i*a;
    z = N*ifft(spec); z = z(mod(k,N)+1); z = z(:);
    S.rf(:,j) = real(z); S.env(:,j) = abs(z);
    % Since f H(f)>=0, the global envelope maximum is at tau=0.
    % Find the first positive half-maximum crossing. Refine on the integral,
    % independently of the display grid, and use envelope symmetry.
    i = find(S.tau_ns>0 & S.env(:,j)<=sum(a),1);
    assert(~isempty(i),'Increase the time range to bracket half maximum.');
    h = @(t) abs(sum(a.*exp(1i*omega*(t*1e-9))))/sum(a) - 0.5;
    S.FWHM_ns(j) = 2*fzero(h,[S.tau_ns(i-1) S.tau_ns(i)]);
end
S.FWHM_um = S.FWHM_ns*c/1000;  % one-way PA, no factor of two
S.rfNorm = S.rf./max(abs(S.rf),[],1); S.envNorm = S.env./max(S.env,[],1);
S.broadening_pct = 100*(S.FWHM_um([2 4])./S.FWHM_um([1 3])-1);
% Independent time-domain checks of the untruncated Gaussian and the
% rectangular reference. Both use unit frequency-response amplitudes.
t = S.tau_ns*1e-9; wc = 2*pi*fc_MHz*1e6; sw = 2*pi*sigma*1e6;
S.gaussian_exact = -2*sqrt(2*pi)*sigma*1e6/g0*exp(-0.5*(sw*t).^2).* ...
    (sw^2*t.*cos(wc*t) + wc*sin(wc*t));
nz = t~=0; u = t(nz); l = 2*pi*2e6; r = 2*pi*42e6;
S.flat_exact = zeros(size(t));
S.flat_exact(nz) = ((r*cos(r*u)-l*cos(l*u)).*u-sin(r*u)+sin(l*u))./(pi*u.^2);
S.relError = [max(abs(S.flat_exact-S.rf(:,1)))/max(abs(S.flat_exact)),...
    max(abs(S.gaussian_exact-S.rf(:,5)))/max(abs(S.gaussian_exact))];
assert(all(S.relError < 1e-7),'Analytic RF check failed. Refine df.');
assert(max(abs(S.envNorm-flipud(S.envNorm)),[],'all')<1e-8);
S.results = table(string(S.keys(:)),S.FWHM_ns,S.FWHM_um,...
    'VariableNames',{'Response','Envelope_FWHM_ns','Axial_FWHM_um'});
disp(S.results)
fprintf('Broadening for hard limits %.4f%% and tapered limits %.4f%%\n',S.broadening_pct);
fprintf('Maximum RF errors relative to peak: flat %.3g, full Gaussian %.3g\n',S.relError);
writetable(S.results,fullfile(out,'point_PA_widths.csv'));
save(fullfile(out,'point_PA_signals.mat'),'S');
plotRestore(S,out);
plotPoint(S,out,[1 2],'Matched 2-42 MHz limits','point_PA_comparison.png');
plotPoint(S,out,[3 4],'Shared 2-42 MHz taper','point_PA_taper.png');
end

function plotPoint(S,out,pair,heading,name)
visibility='off'; if usejava('desktop'), visibility='on'; end
fig=figure('Color','white','Units','pixels','Position',[30 50 1370 540],...
    'Visible',visibility,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial');
L=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
title(L,['Instantaneous PA point absorber     |     ' heading],'FontSize',18);
subtitle(L,sprintf('Gaussian receiver centered at %.1f MHz    /    Frequency standard deviation %.2f MHz    /    Sound speed %.0f m/s',...
    S.fc_MHz,S.sigma_MHz,S.c_m_s),'FontSize',12);
C=[0.06 .34 .63; .82 .29 .08]; F=S.FWHM_um(pair);
ax=nexttile(L); hold(ax,'on'); yline(ax,0,'Color',[.67 .72 .77],'HandleVisibility','off');
for n=1:2
    plot(ax,S.tau_ns,S.rfNorm(:,pair(n)),'Color',C(n,:),'LineWidth',2.2);
end
xlim(ax,[-80 80]); xticks(ax,-80:20:80); ylim(ax,[-1.12 1.12]);
xlabel(ax,'Time relative to arrival (ns)'); ylabel(ax,'Normalized RF pressure');
title(ax,'Signed PA waveform'); formatAx(ax);
legend(ax,{'Flat receiver','Gaussian receiver'},'Location','northeast','Box','off','FontSize',11);
ax=nexttile(L); hold(ax,'on'); 
yline(ax,.5,'--','Color',[.46 .5 .57],'LineWidth',1.2,'HandleVisibility','off');
for n=1:2
    plot(ax,S.z_um,S.envNorm(:,pair(n)),'Color',C(n,:),'LineWidth',2.4);
    plot(ax,[-.5 .5]*F(n),[.5 .5],'o','MarkerSize',7,'MarkerFaceColor',C(n,:),...
        'MarkerEdgeColor','w','LineWidth',1,'HandleVisibility','off');
end
xlim(ax,[-110 110]); xticks(ax,-100:25:100); ylim(ax,[0 1.08]); yticks(ax,0:.25:1);
xlabel(ax,'Axial offset (\mum)'); ylabel(ax,'Normalized Hilbert envelope');
title(ax,sprintf('Axial FWHM increases by %.1f%%',100*(F(2)/F(1)-1))); formatAx(ax);
text(ax,-104,.97,'FWHM','FontSize',11,'FontWeight','bold');
text(ax,-104,.88,sprintf('Flat   %.2f \\mum',F(1)),'Color',C(1,:),'FontWeight','bold','FontSize',11);
text(ax,-104,.80,sprintf('Gaussian   %.2f \\mum',F(2)),'Color',C(2,:),'FontWeight','bold','FontSize',11);
exportgraphics(fig,fullfile(out,name),'Resolution',135,'BackgroundColor','white');
if strcmp(visibility,'off'), close(fig); end
end

function formatAx(ax)
set(ax,'FontSize',11.5,'TickDir','out','Box','off','TickLength',[0.009 0.009],...
    'XColor',[.14 .2 .27],'YColor',[.14 .2 .27],'YGrid','on','GridAlpha',.12);
end
function plotRestore(S,out)
visibility='off'; if usejava('desktop'), visibility='on'; end
fig=figure('Color','white','Units','pixels','Position',[30 50 1280 500],...
    'Visible',visibility,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial');
L=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
C=[0.06 .34 .63; .82 .29 .08; .01 .46 .38];
title(L,'Regularized correction with a known Gaussian response','FontSize',18);
subtitle(L,'Noise-free point source   /   2-42 MHz   /   \lambda = 0.005','FontSize',12);
j=[1 2 6]; styles={'--','-',':'};
ax=nexttile(L); hold(ax,'on');
for n=1:3
    plot(ax,S.f_MHz,S.H(:,j(n)),'Color',C(n,:),'LineStyle',styles{n},'LineWidth',2.5);
end
formatAx(ax); xlim(ax,[0 45]); ylim(ax,[0 1.12]); title(ax,'Effective receiver magnitude');
xlabel(ax,'Frequency (MHz)'); ylabel(ax,'Relative magnitude');
legend(ax,{'Flat','Gaussian','Corrected Gaussian'},'Box','off','Location','south');
ax=nexttile(L); hold(ax,'on'); yline(ax,.5,'--','Color',[.46 .5 .57],'HandleVisibility','off');
for n=1:3
    plot(ax,S.z_um,S.envNorm(:,j(n)),'Color',C(n,:),'LineStyle',styles{n},'LineWidth',2.6);
end
formatAx(ax); xlim(ax,[-105 105]); ylim(ax,[0 1.12]); title(ax,'Axial envelope after correction');
xlabel(ax,'Axial offset (\mum)'); ylabel(ax,'Normalized amplitude');
for n=1:3
    text(ax,-98,1.02-.095*(n-1),sprintf('%.2f \\mum',S.FWHM_um(j(n))),...
        'Color',C(n,:),'FontWeight','bold','FontSize',11);
end
exportgraphics(fig,fullfile(out,'point_PA_restoration.png'),'Resolution',140,'BackgroundColor','white');
if strcmp(visibility,'off'), close(fig); end
end
