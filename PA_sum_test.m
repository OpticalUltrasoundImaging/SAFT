% Test code on the sum PA data from the wire phantoms at different depths
clear;
close all;
% time delay multiplier
delay_multiplier = 1.5;
% whether perform normalization
normalization = 1;
load(fullfile(pwd,'orig_data/PA_sum.mat'));
% DataFolder = fullfile(pwd,'SAFT_param.mat');
SAFT_param = load('SAFT_param.mat').SAFT_param;
SAFT_param.time_delay = SAFT_param.time_delay * delay_multiplier;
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
[PA, PA_saft, PA_saft_cf] = PA_SAFT_test(PA, SAFT_param, normalization);

figure;
imagesc((1:N_ascan),z,PA_saft_cf');
colormap(cm);

%% Image reconstruction
% filter parameter
n = 260;
f = [0, 0.1, 0.1, 0.25, 0.25, 1];
m = [0, 0, 1, 1, 0, 0];
db1 = 40;
db2 = 40;
db3 = 45;
% SAFT
PA_filt_raw = zeros(size(PA));
PA_filt_saft = zeros(size(PA));
PA_filt_saft_cf = zeros(size(PA));
for i = 1:size(PA, 1)
    PA_filt_raw(i,:) = PA_reconstruction(PA(i,:), n ,f, m, db1);
    PA_filt_saft(i,:) = PA_reconstruction(PA_saft(i,:), n ,f, m, db2);
    PA_filt_saft_cf(i,:) = PA_reconstruction(PA_saft_cf(i,:), n ,f, m, db3);
end