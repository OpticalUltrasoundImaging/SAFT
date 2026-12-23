% PA SAFT code tested on Sitai's wire phantom data (should be? confirm)
% Modified from C:\Users\Admin\OneDrive - Washington University in St.
% Louis\MATLAB codes\SAFT\20231107SAFT\SAFT_pa_1_mFile_test_1.m
% OCT 12, 2025: The max position of SAFT of filenumber_end is incorrect
clear all; close all;
%% Load data
% Load colormap
cm = getColorMap();
% Load PA data
PAFolder = 'C:\Users\Admin\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai';
% PAFolder = '/Users/wanglukai/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/experiment data/20231201Sitai';
filename = '112221';
filenumber_step = 10;
filenumber_start = 50;
filenumber_end = 300;
%% Basic parameters
rp = 6.2;
% Whether save the figures
savefig = 1;
% whether perform normalization
normalization = 1;
% time delay multiplier
delay_multiplier = 1.5;
%% Load SAFT parameters
% multiplier of time-delay
ParentFolder = pwd;
DataFolder = fullfile(ParentFolder,'SAFT_param.mat');
SAFT_param = load(DataFolder).SAFT_param;
SAFT_param.time_delay = SAFT_param.time_delay * delay_multiplier;
% Load filter
filter = load('PA_filter.mat').filter;
% SAFT_param.N_saft(934:1126) = 2;
%% Folder to save figures
BackupFolder = fullfile(ParentFolder,'wire_phantom',num2str(delay_multiplier));
if ~exist(BackupFolder)
    mkdir(BackupFolder);
end
%% Basic parameters
% Sound speed [m/s]
vs = 1.5e3;
% sampling frequency [Hz]
fs = 180e6;
% timestep [ns]
dt = 1 / fs * 1e9;
% spatial stepsize [mm]
dr = vs * dt * 1e-6;
% transducer focal length [mm], NA and diameter [mm]
transducer.f = 15;
transducer.d = 8.5;
transducer.angle = asin(transducer.d/(2*transducer.f));
transducer.NA = transducer.d/(2*transducer.f);

%% SAFT parameters
% Filter parameters:
n = 260;
f = [0, 0.1, 0.1, 0.25, 0.25, 1];
m = [0, 0, 1, 1, 0, 0];
db1 = 45;
db2 = 45;
db3 = 45;
filter.n = n;
filter.f = f;
filter.m = m;
filter.db = db1;

% depth from which SAFT is started [mm]
zs = transducer.f * (1-cos(transducer.angle));
% A-lines number on each side plus the center of SAFT for each depth: from
% Nsz to (Nez-1)
Nm_saft = zeros(SAFT_param.Nez-SAFT_param.Nsz, 1);
% starting radius of SAFT
rs = rp + SAFT_param.Nsz * dr;

for filenumber = filenumber_start:filenumber_step:filenumber_end
    tmp = ReadFilePAUS(PAFolder,filenumber,filename);
    % Cropping
    N = 2500;
    PA = tmp{1}(1:N,:);
    % A-scan number each roration
    N_ascan = 1000;
    % angle stepsize in each rotation
    da = 2 * pi / N_ascan;
    % depth steps
    z = rp + dr * (1:size(PA, 1));
    % pre-processing: crop out near-field signal and recovery ultrasound
    PA(1:200,:) = 0;
    PA = PA(1:2500,:)';
    % visualize
    figure;
    imagesc(PA');
    colormap(cm);
    % %% SAFT
    % [PA, PA_saft, PA_saft_cf] = PA_SAFT(PA, SAFT_param);
    % figure;
    % imagesc((1:N_ascan),z,PA');
    % colormap(cm);
    % % colorbar;
    % clim([-0.2, 0.2]);
    % set(gca,'fontsize',14);
    % xlabel('N_{Ascan}','fontsize',18);
    % ylabel('z[mm]','fontsize',18);
    % title('Raw PA signal');
    % 
    % % Save the figure
    % if savefig == 1
    %     file_name = ['raw_PA_signal_', num2str(filenumber),'.png'];
    %     full_file_path = fullfile(BackupFolder, file_name);
    %     saveas(gcf, full_file_path);
    %     file_name = ['raw_PA_signal_', num2str(filenumber),'.fig'];
    %     full_file_path = fullfile(BackupFolder, file_name);
    %     saveas(gcf, full_file_path);
    % end
    % 
    % figure;
    % imagesc((1:N_ascan),z,PA_saft');
    % colormap(cm);
    % % colorbar;
    % clim([-0.2, 0.2]);
    % set(gca,'fontsize',14);
    % xlabel('N_{Ascan}','fontsize',18);
    % ylabel('z[mm]','fontsize',18);
    % title('PA signal after SAFT');
    % 
    % % Save the figure
    % if savefig == 1
    %     file_name = ['PA_saft_', num2str(filenumber),'.png'];
    %     full_file_path = fullfile(BackupFolder, file_name);
    %     saveas(gcf, full_file_path);
    %     file_name = ['PA_saft_', num2str(filenumber),'.fig'];
    %     full_file_path = fullfile(BackupFolder, file_name);
    %     saveas(gcf, full_file_path);
    % end
    % 
    % figure;
    % imagesc((1:N_ascan),z,PA_saft_cf');
    % colormap(cm);
    % % colorbar;
    % clim([-0.2, 0.2]);
    % set(gca,'fontsize',14);
    % xlabel('N_{Ascan}','fontsize',18);
    % ylabel('z[mm]','fontsize',18);
    % title('PA signal after SAFT+CF');
    % 
    % % Save the figure
    % if savefig == 1
    %     file_name = ['PA_saft_cf_', num2str(filenumber),'.png'];
    %     full_file_path = fullfile(BackupFolder, file_name);
    %     saveas(gcf, full_file_path);
    %     file_name = ['PA_saft_cf_', num2str(filenumber),'.fig'];
    %     full_file_path = fullfile(BackupFolder, file_name);
    %     saveas(gcf, full_file_path);
    % end
    % %% Image reconstruction
    % % SAFT
    % PA_filt_raw = zeros(size(PA));
    % PA_filt_saft = zeros(size(PA));
    % PA_filt_saft_cf = zeros(size(PA));
    % for i = 1:size(PA, 1)
    %     PA_filt_raw(i,:) = PA_reconstruction(PA(i,:), filter);
    %     PA_filt_saft(i,:) = PA_reconstruction(PA_saft(i,:), filter);
    %     PA_filt_saft_cf(i,:) = PA_reconstruction(PA_saft_cf(i,:), filter);
    % end
    % if normalization == 1
    %     for iz = (SAFT_param.Nsz+1):SAFT_param.Nez
    %         PA_filt_raw(:,iz) = PA_filt_raw(:,iz) / SAFT_param.norm_raw(iz-SAFT_param.Nsz);
    %         PA_filt_saft(:,iz) = PA_filt_saft(:,iz) / SAFT_param.amp_norm(iz-SAFT_param.Nsz);
    %         PA_filt_saft_cf(:,iz) = PA_filt_saft_cf(:,iz) / SAFT_param.norm_saftcf(iz-SAFT_param.Nsz);
    %     end
    % end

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
    if savefig == 1
        % full_file_path = fullfile(backupfolder, file_name);
        % saveas(gcf, full_file_path);
        file_name = ['raw_PA_recon_', num2str(filenumber),'_db=',num2str(db1),'.png'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
        file_name = ['raw_PA_recon_', num2str(filenumber),'_db=',num2str(db1),'.fig'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
    end

    %% Save filtered data (figures + .mat)
    if savefig == 1
        % --- maxima (by absolute value) and positions ------------------------
        % RAW
        [val_raw, idx_raw] = max(abs(PA_filt_raw(:)));
        [i_raw, j_raw]     = ind2sub(size(PA_filt_raw), idx_raw);

        % SAFT
        [val_saft, idx_saft] = max(abs(PA_filt_saft(:)));
        [i_saft, j_saft]     = ind2sub(size(PA_filt_saft), idx_saft);

        % SAFT+CF
        [val_saftcf, idx_saftcf] = max(abs(PA_filt_saft_cf(:)));
        [i_saftcf, j_saftcf]     = ind2sub(size(PA_filt_saft_cf), idx_saftcf);

        % Pack results (row = A-scan index, col = depth index)
        maxInfo = struct( ...
            'raw',   struct('val_abs', val_raw,   'lin_idx', idx_raw,   'i_ascan', i_raw,   'iz', j_raw), ...
            'saft',  struct('val_abs', val_saft,  'lin_idx', idx_saft,  'i_ascan', i_saft,  'iz', j_saft), ...
            'saftcf',struct('val_abs', val_saftcf,'lin_idx', idx_saftcf,'i_ascan', i_saftcf,'iz', j_saftcf) ...
            );
        % ---------------------------------------------------------------------

        % 1) Save the numeric arrays + parameters + maxima
        mat_path = fullfile(BackupFolder, sprintf('filtered_%s_%d.mat', filename, filenumber));
        save(mat_path, ...
            'PA_filt_raw', 'PA_filt_saft', 'PA_filt_saft_cf', ...
            'n','f','m','db1','db2','db3', ...
            'maxInfo', ...
            '-v7.3');

        % 2) Save figures (hidden to avoid popping windows)
        % RAW
        fh = figure('Visible','off');
        imagesc(PA_filt_raw); axis image; colorbar; colormap(cm);
        title(sprintf('Filtered RAW (db=%d), file %s_%d', db1, filename, filenumber), 'Interpreter','none');
        png_path = fullfile(BackupFolder, sprintf('filt_raw_%s_%d.png', filename, filenumber));
        fig_path = fullfile(BackupFolder, sprintf('filt_raw_%s_%d.fig', filename, filenumber));
        saveas(fh, png_path); saveas(fh, fig_path); close(fh);

        % SAFT
        fh = figure('Visible','off');
        imagesc(PA_filt_saft); axis image; colorbar; colormap(cm);
        title(sprintf('Filtered SAFT (db=%d), file %s_%d', db2, filename, filenumber), 'Interpreter','none');
        png_path = fullfile(BackupFolder, sprintf('filt_saft_%s_%d.png', filename, filenumber));
        fig_path = fullfile(BackupFolder, sprintf('filt_saft_%s_%d.fig', filename, filenumber));
        saveas(fh, png_path); saveas(fh, fig_path); close(fh);

        % SAFT + CF
        fh = figure('Visible','off');
        imagesc(PA_filt_saft_cf); axis image; colorbar; colormap(cm);
        title(sprintf('Filtered SAFT+CF (db=%d), file %s_%d', db3, filename, filenumber), 'Interpreter','none');
        png_path = fullfile(BackupFolder, sprintf('filt_saft_cf_%s_%d.png', filename, filenumber));
        fig_path = fullfile(BackupFolder, sprintf('filt_saft_cf_%s_%d.fig', filename, filenumber));
        saveas(fh, png_path); saveas(fh, fig_path); close(fh);
    else
        % If not saving, still show quick previews
        figure; imagesc(PA_filt_raw);       title('Filtered RAW');       colormap(cm); colorbar;
        figure; imagesc(PA_filt_saft);      title('Filtered SAFT');      colormap(cm); colorbar;
        figure; imagesc(PA_filt_saft_cf);   title('Filtered SAFT+CF');   colormap(cm); colorbar;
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
    if savefig == 1
        file_name = ['PA_saft_recon_', num2str(filenumber),'_db=',num2str(db2),'.png'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
        file_name = ['PA_saft_recon_', num2str(filenumber),'_db=',num2str(db2),'.fig'];
        full_file_path = fullfile(BackupFolder, file_name);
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
    if savefig == 1
        file_name = ['PA_saft_cf_recon_', num2str(filenumber),'_db=',num2str(db3),'.png'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
        file_name = ['PA_saft_cf_recon_', num2str(filenumber),'_db=',num2str(db3),'.fig'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
        % file_name = 'PA_saft_cf_recon.tiff';
        % full_file_path = fullfile(backupfolder, file_name);
        % saveas(gcf, full_file_path);
        clim([0 cs]);
        file_name = ['PA_saft_cf_recon_', num2str(filenumber),'_db=',num2str(db3),'cs=',num2str(cs),'.png'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
        file_name = ['PA_saft_cf_recon_', num2str(filenumber),'_db=',num2str(db3),'cs=',num2str(cs),'.fig'];
        full_file_path = fullfile(BackupFolder, file_name);
        saveas(gcf, full_file_path);
    end

    close all;
end