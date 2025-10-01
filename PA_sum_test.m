% Test code on the sum PA data from the wire phantoms at different depths
clear;
close all;
%% Basic parameters
% time delay multiplier
delay_multiplier = 1.5;
% whether perform normalization
normalization = 1;
% Whether save the data and figs
savedata = 1;
load(fullfile(pwd,'orig_data/PA_sum.mat'));
% DataFolder = fullfile(pwd,'SAFT_param.mat');
SAFT_param = load('SAFT_param.mat').SAFT_param;
SAFT_param.time_delay = SAFT_param.time_delay * delay_multiplier;
% Load filter
filter = load('PA_filter.mat').filter;
% Load colormap
cm = getColorMap();
rp = 6.2;
% Sound speed [m/s]
vs = 1.5e3;
% sampling frequency [Hz]
fs = 180e6;
% timestep [ns]
dt = 1 / fs * 1e9;
% spatial stepsize [mm]
dr = vs * dt * 1e-6;
N = 2500;
PA = PA(1:N,:);
% A-scan number each roration
N_ascan = 1000;
% angle stepsize in each rotation
da = 2 * pi / N_ascan;
% depth steps
z = rp + dr * (1:size(PA, 1));
% pre-processing: crop out near-field signal and recovery ultrasound
PA(1:600,:) = 0;
PA = PA(1:2500,:)';
% visualize
figure;
imagesc(PA');
colormap(cm);
%% Saving folders
FigFolder = fullfile(pwd,'PA_sum test','figs',num2str(normalization));
if ~exist(FigFolder)
    mkdir(FigFolder);
end
DataFolder = fullfile(pwd,'PA_sum test','data',num2str(normalization));
if ~exist(DataFolder)
    mkdir(DataFolder);
end

%% SAFT and Image reconstruction
[PA, PA_saft, PA_saft_cf, PA_filt_raw, PA_filt_saft, PA_filt_saft_cf] = PA_saft_pipeline(PA, SAFT_param, filter, normalization);
%% Image reconstruction in cylindrical coordinates
r1 = rp + dr * (1:size(PA, 2));
% polar coordinates of PA signals, -pi because atan2 in T2 ranges in
% (-pi,pi)
[T1, R1] = meshgrid(da*(1:N_ascan)-pi,r1);
% convert Cartesian coordinates into polar coordinates
L = ceil(max(r1));
x = linspace(-L, L, 2048);
y = x;
[X, Y] = meshgrid(x, y);
T2 = atan2(X, Y);
R2 = sqrt(X.^2+Y.^2);
PA_cartesian = interp2(T1,R1,PA_filt_raw',T2,R2,'linear',0);
PA_saft_cartesian = interp2(T1,R1,PA_filt_saft',T2,R2,'linear',0);
PA_saft_cf_cartesian = interp2(T1,R1,PA_filt_saft_cf',T2,R2,'linear',0);

figure;
PA_cartesian = PA_cartesian / max(abs(PA_cartesian(:)));
imagesc(x,y,PA_cartesian);
% imshow(PA_cartesian);
colormap('hot');
axis square;

% xlim([14 17]); ylim([14 17]);
set(gca,'fontsize',14);
xlabel('x[mm]','fontsize',18);
ylabel('y[mm]','fontsize',18);
title('Reconstruction with raw PA data','fontsize',20);

% Save the figure
if savedata == 1
    file_name = ['raw_PA_recon_db=',num2str(filter.db),'.png'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
    file_name = ['raw_PA_recon_db=',num2str(filter.db),'.fig'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
end

figure;
PA_saft_cartesian = PA_saft_cartesian / max(abs(PA_saft_cartesian(:)));
imagesc(x,y,PA_saft_cartesian);
colormap('hot');
axis square;

% xlim([14 17]); ylim([14 17]);
set(gca,'fontsize',14);
xlabel('x[mm]','fontsize',18);
ylabel('y[mm]','fontsize',18);
title('PA reconstruction with SAFT','fontsize',20);

% Save the figure
if savedata == 1
    file_name = ['PA_saft_recon_db=',num2str(filter.db),'.png'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
    file_name = ['PA_saft_recon_db=',num2str(filter.db),'.fig'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
end

figure;
% imagesc(PA_saft_cf_cartesian);
PA_saft_cf_cartesian = PA_saft_cf_cartesian / max(abs(PA_saft_cf_cartesian(:)));
imagesc(x,y,PA_saft_cf_cartesian);
colormap('hot');
axis square;

% xlim([14 17]); ylim([14 17]);
set(gca,'fontsize',14);
xlabel('x[mm]','fontsize',18);
ylabel('y[mm]','fontsize',18);
title('PA reconstruction with SAFT+CF','fontsize',20);
% Change colorbar scale, suggested by Sanskar
cs = 0.8;
% Save the figure
if savedata == 1
    file_name = ['PA_saft_cf_recon_db=',num2str(filter.db),'.png'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
    file_name = ['PA_saft_cf_recon_db=',num2str(filter.db),'.fig'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);

    clim([0 cs]);
    file_name = ['PA_saft_cf_recon_db=',num2str(filter.db),'cs=',num2str(cs),'.png'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
    file_name = ['PA_saft_cf_recon_db=',num2str(filter.db),'cs=',num2str(cs),'.fig'];
    full_file_path = fullfile(FigFolder, file_name);
    saveas(gcf, full_file_path);
end

if savedata == 1
    % Descriptive filename
    outName = sprintf('PA_sum_results_delay%.1f.mat', delay_multiplier);

    % Save with -v7.3 (HDF5; supports large variables >2GB)
    save(fullfile(DataFolder, outName), ...
        'PA','PA_saft','PA_saft_cf', ...
        'PA_filt_raw','PA_filt_saft','PA_filt_saft_cf', ...
        'PA_cartesian','PA_saft_cartesian','PA_saft_cf_cartesian', ...
        'rp','vs','fs','dr','filter', ...
        'SAFT_param','cs', ...
        '-v7.3');
end