clear;
close all;
% Basic parameters from C:\Users\wlk9\OneDrive - Washington University in
% St. Louis\MATLAB
% codes\SAFT\20231107SAFT\Taylor_SAFT\PA_wirephantom_SAFT_demo.m  
rp = 6.2;
dz = 0.0083;
z = rp + (1:2500) * dz;
% angle stepsize in each rotation
da = 2 * pi / 1000;

filenumber_step = 10;
filenumber_start = 50;
filenumber_end = 300;
filenumber = filenumber_start:filenumber_step:filenumber_end;
% time delay multiplier
delay_multiplier = 1.5;
DataFolder = fullfile(pwd,'wire_phantom',num2str(delay_multiplier));
centroidInfo = load(fullfile(DataFolder,'centroidInfo.mat')).centroidInfo;
% Depths of centroid
z_raw = centroidInfo.raw(:,2) * dz; 
z_saft = centroidInfo.saft(:,2) * dz; 
z_saftcf = centroidInfo.saftcf(:,2) * dz; 
z_ave = (z_raw + z_saft + z_saftcf) / 3;
%% FWHM analysis
% FWHM arrays
FWHM_raw = zeros(size(filenumber));
FWHM_saft = zeros(size(filenumber));
FWHM_saftcf = zeros(size(filenumber));
% Range of ROI
x_range = 50; z_range = 50;
for i = 1:numel(filenumber)
    % load(fullfile(DataFolder,['filtered_112221_', num2str(filenumber(i)),'.mat']));
    % ROI_raw = PA_filt_raw(centroidInfo.raw(i,1)-x_range:centroidInfo.raw(i,1)+x_range, centroidInfo.raw(i,2)-z_range:centroidInfo.raw(i,2)+z_range);
    S = load(fullfile(DataFolder, sprintf('filtered_112221_%d.mat', filenumber(i))));
    PA_filt_raw     = S.PA_filt_raw;
    PA_filt_saft    = S.PA_filt_saft;
    PA_filt_saft_cf = S.PA_filt_saft_cf;

    % Center (row=i_ascan, col=iz)
    r0 = centroidInfo.raw(i,1);
    c0 = centroidInfo.raw(i,2);

    % Clamp to valid indices for RAW
    [nRows, nCols] = size(PA_filt_raw);
    r1 = max(1, r0 - x_range);
    r2 = min(nRows, r0 + x_range);
    c1 = max(1, c0 - z_range);
    c2 = min(nCols, c0 + z_range);

    ROI_raw = PA_filt_raw(r1:r2, c1:c2);
    FWHM_raw(i) = FWHM_calc(ROI_raw,z_raw(i),da);
    ROI_saft = PA_filt_saft(r1:r2, c1:c2);
    FWHM_saft(i) = FWHM_calc(ROI_saft,z_saft(i),da);
    ROI_saft_cf = PA_filt_saft_cf(r1:r2, c1:c2);
    FWHM_saftcf(i) = FWHM_calc(ROI_saft_cf,z_saftcf(i),da);

end
z_ave = z_ave';
% figure; plot(z_ave,FWHM_raw,z_ave,FWHM_saftcf);
% Crop out the focal region
z_ave = horzcat(z_ave(1:9), z_ave(15:end));
FWHM_raw = horzcat(FWHM_raw(1:9), FWHM_raw(15:end));
FWHM_saftcf = horzcat(FWHM_saftcf(1:9), FWHM_saftcf(15:end));
% Theoretical resolution
transducer.d = 8.5;        % transducer diameter [mm]
transducer.fc = 25e6;      % transducer central frequency [Hz]
vs = 1.5e6;                % sound speed [mm/s]
lambda = vs / transducer.fc; % sound wavelength [mm]
FWHM_theory = zeros(size(z_ave));
for i = 1:numel(z_ave)
    r = sqrt((transducer.d/2)^2+z_ave(i)^2);
    NA = transducer.d/(2*r);
    FWHM_theory(i) = lambda / (0.9*NA);
end
figure; 
plot(z_ave,FWHM_raw,'-o',z_ave,FWHM_saftcf,'-o',z_ave,FWHM_theory,'-o','linewidth',2);
xlim([6.9 20]);
set(gca,'fontsize',14);
legend('Original','SAFT','Theory','fontsize',16);
xlabel('z [mm]','fontsize',18);
ylabel('FWHM [mm]','fontsize',18);
title('Transverse spot size','fontsize',20);

%% SNR and contrast analysis
% Basic parameters
dB_thre = 20;
idx_start = 765;
% SNR and contrast arrays
SNR_dB_raw = zeros(size(filenumber));
Contrast_dB_raw = zeros(size(filenumber));
SNR_lin_raw = zeros(size(filenumber));
Contrast_lin_raw = zeros(size(filenumber));
SNR_dB_saft_cf = zeros(size(filenumber));
Contrast_dB_saft_cf = zeros(size(filenumber));
SNR_lin_saft_cf = zeros(size(filenumber));
Contrast_lin_saft_cf = zeros(size(filenumber));

for i = 1:numel(filenumber)
    % load(fullfile(DataFolder,['filtered_112221_', num2str(filenumber(i)),'.mat']));
    % ROI_raw = PA_filt_raw(centroidInfo.raw(i,1)-x_range:centroidInfo.raw(i,1)+x_range, centroidInfo.raw(i,2)-z_range:centroidInfo.raw(i,2)+z_range);
    S = load(fullfile(DataFolder, sprintf('filtered_112221_%d.mat', filenumber(i))));
    PA_filt_raw     = S.PA_filt_raw;
    PA_filt_saft    = S.PA_filt_saft;
    PA_filt_saft_cf = S.PA_filt_saft_cf;

    % Center (row=i_ascan, col=iz)
    r0 = centroidInfo.raw(i,1);
    c0 = centroidInfo.raw(i,2);

    % Clamp to valid indices for RAW
    [nRows, nCols] = size(PA_filt_raw);
    r1 = max(1, r0 - x_range);
    r2 = min(nRows, r0 + x_range);
    c1 = max(1, c0 - z_range);
    c2 = min(nCols, c0 + z_range);

    PA_tmp = zeros(size(PA_filt_raw));
    PA_tmp(r1:r2, c1:c2) = PA_filt_raw(r1:r2, c1:c2);
    [~, lin_idx] = max(PA_tmp(:));   
    [col_idx_raw, row_idx_raw] = ind2sub(size(PA_tmp), lin_idx);
    PA_tmp = zeros(size(PA_filt_saft));
    PA_tmp(r1:r2, c1:c2) = PA_filt_saft(r1:r2, c1:c2);
    [~, lin_idx] = max(PA_tmp(:));   
    [col_idx_saft, row_idx_saft] = ind2sub(size(PA_tmp), lin_idx);
    PA_tmp = zeros(size(PA_filt_saft_cf));
    PA_tmp(r1:r2, c1:c2) = PA_filt_saft_cf(r1:r2, c1:c2);
    [~, lin_idx] = max(PA_tmp(:));   
    [col_idx_saft_cf, row_idx_saft_cf] = ind2sub(size(PA_tmp), lin_idx);
    clear PA_tmp;


    % Center (row=i_ascan, col=iz)
    % r0 = centroidInfo.raw(i,1);
    % Extract 1D PA signal array
    PA_1D_raw = PA_filt_raw(col_idx_raw,:);
    % PA_1D_saft = PA_filt_saft(col_idx_saft,:);
    PA_1D_saft_cf = PA_filt_saft_cf(col_idx_saft_cf,:);
    % figure; hold on;
    % plot(PA_1D_raw);
    % plot(PA_1D_saft_cf);
    % legend('PA_1D_raw','PA_1D_saft_cf');

    [SNR_dB_raw(i), Contrast_dB_raw(i), SNR_lin_raw(i), Contrast_lin_raw(i), ~] = PA_snr_contrast(PA_1D_raw, row_idx_raw, dB_thre, idx_start);
    [SNR_dB_saft_cf(i), Contrast_dB_saft_cf(i), SNR_lin_saft_cf(i), Contrast_lin_saft_cf(i), ~] = PA_snr_contrast(PA_1D_saft_cf, row_idx_saft_cf, dB_thre, idx_start);
end
Contrast_dB_raw = horzcat(Contrast_dB_raw(1:9), Contrast_dB_raw(15:end));
SNR_dB_raw = horzcat(SNR_dB_raw(1:9), SNR_dB_raw(15:end));
Contrast_dB_saft_cf = horzcat(Contrast_dB_saft_cf(1:9), Contrast_dB_saft_cf(15:end));
SNR_dB_saft_cf = horzcat(SNR_dB_saft_cf(1:9), SNR_dB_saft_cf(15:end));
figure; hold on; plot(z_ave, Contrast_dB_raw,'-o', z_ave, Contrast_dB_saft_cf,'-o', 'linewidth', 2); 
legend('Original','SAFT','fontsize',16);
xlabel('z [mm]','fontsize',18);
ylabel('Contrast [dB]','fontsize',18);

figure; hold on; plot(z_ave, SNR_dB_raw,'-o', z_ave, SNR_dB_saft_cf,'-o', 'linewidth', 2); 
legend('Original','SAFT','fontsize',16);
xlabel('z [mm]','fontsize',18);
ylabel('SNR [dB]','fontsize',18);