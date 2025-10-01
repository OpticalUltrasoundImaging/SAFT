% Update energy normalization based on the results from
% PA_wirephantom_SAFT_test.m 
clear;
close all;
%% Basic parameters
% time delay multiplier
delay_multiplier = 1.5;
dz = 0.0083;
% Range of ROI
x_range = 50; z_range = 50;
%% Load data
% Load coordinate information
DataFolder = fullfile(pwd,'wire_phantom',num2str(delay_multiplier));
centroidInfo = load(fullfile(DataFolder,'centroidInfo.mat')).centroidInfo;
% Depths of centroid
z_raw = centroidInfo.raw(:,2) * dz; 
z_saft = centroidInfo.saft(:,2) * dz; 
z_saftcf = centroidInfo.saftcf(:,2) * dz; 
z_ave = (z_raw + z_saft + z_saftcf) / 3;

DataFolder = fullfile(pwd,'wire_phantom', 'energy_test', num2str(delay_multiplier));
filenumber_step = 10;
filenumber_start = 50;
filenumber_end = 300;
filenumber = filenumber_start:filenumber_step:filenumber_end;
max_raw = zeros(size(filenumber));
max_saft = zeros(size(filenumber));
max_saft_cf = zeros(size(filenumber));
for i = 1:numel(filenumber)
    % load(fullfile(DataFolder,['filtered_112221_', num2str(filenumber(i)),'.mat']));
    % ROI_raw = PA_filt_raw(centroidInfo.raw(i,1)-x_range:centroidInfo.raw(i,1)+x_range, centroidInfo.raw(i,2)-z_range:centroidInfo.raw(i,2)+z_range);
    S = load(fullfile(DataFolder, sprintf('filtered_112221_%d.mat', filenumber(i))));
    PA_filt_raw     = S.PA_filt_raw;
    PA_filt_saft    = S.PA_filt_saft;
    PA_filt_saft_cf = S.PA_filt_saft_cf;

    % PA_filt_raw     = abs(S.PA);
    % PA_filt_saft    = abs(S.PA_saft);
    % PA_filt_saft_cf = abs(S.PA_saft_cf);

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
    max_raw(i) = max(ROI_raw(:));
    ROI_saft = PA_filt_saft(r1:r2, c1:c2);
    max_saft(i) = max(ROI_saft(:));
    ROI_saft_cf = PA_filt_saft_cf(r1:r2, c1:c2);
    max_saft_cf(i) = max(ROI_saft_cf(:));
end
figure; hold on;
plot(z_ave, max_raw); plot(z_ave, max_saft); plot(z_ave, max_saft_cf);
legend('Original','SAFT','SAFT+CF');




% Inputs: z_ave, max_raw, max_saft, max_saft_cf
% (1) prep: columnize, remove NaNs/Infs, sort by z
prep = @(x,y) deal( ...
    x(:), y(:), ...
    ~isfinite(x(:)) | ~isfinite(y(:)) );

[z1,y1,bad] = prep(z_ave, max_raw);       z1(bad)=[]; y1(bad)=[];
[z2,y2,bad] = prep(z_ave, max_saft);      z2(bad)=[]; y2(bad)=[];
[z3,y3,bad] = prep(z_ave, max_saft_cf);   z3(bad)=[]; y3(bad)=[];

[z1,ord] = sort(z1); y1 = y1(ord);
[z2,ord] = sort(z2); y2 = y2(ord);
[z3,ord] = sort(z3); y3 = y3(ord);

% (2) smoothing-spline fits (let MATLAB pick smoothing parameter)
f_raw     = fit(z1, y1, 'smoothingspline');            % or add 'SmoothingParam',0.95
f_saft    = fit(z2, y2, 'smoothingspline');
f_saft_cf = fit(z3, y3, 'smoothingspline');

% (3) evaluate on a dense grid for smooth plotting
zq = linspace(min(z_ave), max(z_ave), 1000).';
yq_raw     = f_raw(zq);
yq_saft    = f_saft(zq);
yq_saft_cf = f_saft_cf(zq);

% (4) plot
figure; hold on; grid on;
plot(z_ave, max_raw,     'o', 'DisplayName','Original (data)');
plot(z_ave, max_saft,    'o', 'DisplayName','SAFT (data)');
plot(z_ave, max_saft_cf, 'o', 'DisplayName','SAFT+CF (data)');
plot(zq, yq_raw,     '-', 'LineWidth',1.8, 'DisplayName','Original (spline)');
plot(zq, yq_saft,    '-', 'LineWidth',1.8, 'DisplayName','SAFT (spline)');
plot(zq, yq_saft_cf, '-', 'LineWidth',1.8, 'DisplayName','SAFT+CF (spline)');
legend('Location','best'); xlabel('z'); ylabel('Amplitude'); title('Spline fits');

%% Energy normalization for SAFT_param
load('SAFT_param.mat');
norm_raw = f_raw(SAFT_param.z_SAFT);
norm_saft = f_saft(SAFT_param.z_SAFT);
norm_saft_cf = f_saft_cf(SAFT_param.z_SAFT);

figure; hold on; grid on;
plot(z_ave, max_raw,     'o', 'DisplayName','Original (data)');
plot(z_ave, max_saft,    'o', 'DisplayName','SAFT (data)');
plot(z_ave, max_saft_cf, 'o', 'DisplayName','SAFT+CF (data)');
plot(SAFT_param.z_SAFT, norm_raw,     '-', 'LineWidth',1.8, 'DisplayName','Original (spline)');
plot(SAFT_param.z_SAFT, norm_saft,    '-', 'LineWidth',1.8, 'DisplayName','SAFT (spline)');
plot(SAFT_param.z_SAFT, norm_saft_cf, '-', 'LineWidth',1.8, 'DisplayName','SAFT+CF (spline)');

norm_raw = norm_raw / max(norm_raw);
norm_saft = norm_saft / max(norm_saft);
norm_saft_cf = norm_saft_cf / max(norm_saft_cf);

% SAFT_param.norm_raw = norm_raw;
% SAFT_param.norm_saft = norm_saft;
% SAFT_param.norm_saft_cf = norm_saft_cf;