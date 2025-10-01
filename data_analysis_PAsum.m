clear;
close all;
%% Load reconstructed PA signal array and centroid info
% time delay multiplier
delay_multiplier = 1.5;
% whether perform normalization
normalization = 1;
DataFolder = fullfile(pwd,'PA_sum test','data',num2str(normalization));
PA_filt_saft_cf = load(fullfile(DataFolder, sprintf('PA_sum_results_delay%.1f.mat', delay_multiplier))).PA_filt_saft_cf;
PA_filt_saft = load(fullfile(DataFolder, sprintf('PA_sum_results_delay%.1f.mat', delay_multiplier))).PA_filt_saft;
PA_filt_raw = load(fullfile(DataFolder, sprintf('PA_sum_results_delay%.1f.mat', delay_multiplier))).PA_filt_raw;
DataFolder = fullfile(pwd,'wire_phantom',num2str(delay_multiplier));
centroidInfo = load(fullfile(DataFolder,'centroidInfo.mat')).centroidInfo;
load('SAFT_param.mat');

% Depths of centroid
dz = 0.0083;
z_raw = centroidInfo.raw(:,2) * dz; 
z_saft = centroidInfo.saft(:,2) * dz; 
z_saftcf = centroidInfo.saftcf(:,2) * dz; 
z_ave = (z_raw + z_saft + z_saftcf) / 3;

filenumber_step = 10;
filenumber_start = 50;
filenumber_end = 300;
filenumber = filenumber_start:filenumber_step:filenumber_end;

max_raw = zeros(size(filenumber));
max_saft = zeros(size(filenumber));
max_saft_cf = zeros(size(filenumber));

% Range of ROI
x_range = 20; z_range = 20;
for i = 1:numel(filenumber)

    % Center (row=i_ascan, col=iz)
    r0 = centroidInfo.raw(i,1);
    c0 = centroidInfo.raw(i,2);

    % Clamp to valid indices for RAW
    [nRows, nCols] = size(PA_filt_saft_cf);
    r1 = max(1, r0 - x_range);
    r2 = min(nRows, r0 + x_range);
    c1 = max(1, c0 - z_range);
    c2 = min(nCols, c0 + z_range);

    ROI_raw = PA_filt_raw(r1:r2, c1:c2);
    ROI_saft = PA_filt_saft(r1:r2, c1:c2);
    ROI_saft_cf = PA_filt_saft_cf(r1:r2, c1:c2);

    k = 5;

    % RAW
    v = ROI_raw(:);
    v = v(isfinite(v));                 % guard against NaNs/Infs
    kraw = min(k, numel(v));            % in case ROI has <5 elements
    max_raw(i) = mean(maxk(v, kraw));   % average of top-k amplitudes

    % SAFT
    v = ROI_saft(:);
    v = v(isfinite(v));                 % guard against NaNs/Infs
    kraw = min(k, numel(v));            % in case ROI has <5 elements
    max_saft(i) = mean(maxk(v, kraw));   % average of top-k amplitudes

    % SAFT+CF
    v = ROI_saft_cf(:);
    v = v(isfinite(v));
    ksaft = min(k, numel(v));
    max_saft_cf(i) = mean(maxk(v, ksaft));


    % figure; imagesc(ROI_raw);
    
end
figure; imagesc(PA_filt_saft_cf);
figure; hold on;
plot(z_ave,max_raw,z_ave,max_saft,z_ave,max_saft_cf); legend('Original','SAFT', 'SAFT+CF');

% Ensure column vectors and remove NaNs/Infs; sort by z
z  = z_ave(:);
y1 = max_raw(:);
y2 = max_saft(:);
y3 = max_saft_cf(:);

good1 = isfinite(z) & isfinite(y1);
good2 = isfinite(z) & isfinite(y2);
good3 = isfinite(z) & isfinite(y3);

[z1,ord1] = sort(z(good1)); y1 = y1(good1); y1 = y1(ord1);
[z2,ord2] = sort(z(good2)); y2 = y2(good2); y2 = y2(ord2);
[z3,ord3] = sort(z(good3)); y3 = y3(good3); y3 = y3(ord3);

% Fit smoothing splines (adjust SmoothingParam if you want more/less smoothness)
f_raw     = fit(z1, y1, 'smoothingspline');                      % or: ,'SmoothingParam',0.9
f_saft  = fit(z2, y2, 'smoothingspline');                      % or: ,'SmoothingParam',0.9
f_saftcf  = fit(z3, y3, 'smoothingspline');                      % or: ,'SmoothingParam',0.9

% Evaluate at the target depths
zq = SAFT_param.z_SAFT(:);                                       % vector of depths (same units as z_ave)
fit_raw_at_z     = f_raw(zq);
fit_saft_at_z     = f_saft(zq);
fit_saftcf_at_z  = f_saftcf(zq);

% (Optional) visualize
zfine = linspace(min(z), max(z), 1000).';
figure; hold on; grid on;
plot(z_ave, max_raw, 'o', 'DisplayName','Original raw');
plot(zfine, f_raw(zfine), '-', 'LineWidth',1.5, 'DisplayName','Raw spline');
plot(z_ave, max_saft, 'o', 'DisplayName','Original raw');
plot(zfine, f_saft(zfine), '-', 'LineWidth',1.5, 'DisplayName','SAFT spline');
plot(z_ave, max_saft_cf, 'o', 'DisplayName','SAFT+CF raw');
plot(zfine, f_saftcf(zfine), '-', 'LineWidth',1.5, 'DisplayName','SAFT+CF spline');
legend; xlabel('z'); ylabel('amplitude');

% SAFT_param.norm_raw = SAFT_param.norm_raw .* fit_raw_at_z;
% SAFT_param.norm_saft = SAFT_param.norm_saft .* fit_saft_at_z;
% SAFT_param.norm_saftcf = SAFT_param.norm_saftcf .* fit_saftcf_at_z;
% SAFT_param.norm_raw = SAFT_param.norm_raw / max(SAFT_param.norm_raw(:));
% SAFT_param.norm_saft = SAFT_param.norm_saft / max(SAFT_param.norm_saft(:));
% SAFT_param.norm_saftcf = SAFT_param.norm_saftcf / max(SAFT_param.norm_saftcf(:));