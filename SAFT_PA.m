% PA SAFT code tested on Sitai's elastography data
% Parameters were obtained with single-scatterer phantom data
clear all; close all;
%% Load data
% Load colormap
cm = getColorMap();

% Load PA data

ParentFolder = pwd; % Current folder
filenumber = 1200;
filename = '013941';
PA = ReadFileOutputPA(ParentFolder,filenumber,filename,2730); 

% pre-processing: crop out near-field signal and recovery ultrasound
PA(1:200,:) = 0;
PA = PA(1:2500,:)';

rp = 6.2;
% sizerdc = 0;
savefig = 0;

% whether perform normalization
normalization = 1;
% visualize
figure; 
imagesc(PA'); 
colormap(cm);

%% Folder to save figures
BackupFolder = fullfile(ParentFolder,'SAFT_PA_3',num2str(filenumber));
if ~exist(BackupFolder)
    mkdir(BackupFolder);
end

%% Load SAFT parameters
% multiplier of time-delay
ParentFolder = pwd;
DataFolder = fullfile(ParentFolder,'af.mat');
load(DataFolder);
DataFolder = fullfile(ParentFolder,'dr.mat');
load(DataFolder);
DataFolder = fullfile(ParentFolder,'zt.mat');
load(DataFolder);
DataFolder = fullfile(ParentFolder,'Nc.mat');
load(DataFolder);
DataFolder = fullfile(ParentFolder,'time_delay.mat');
load(DataFolder);
% Modify the time_delay
time_delay = time_delay * 1.5;
DataFolder = fullfile(ParentFolder,'N_saft.mat');
load(DataFolder);
DataFolder = fullfile(ParentFolder,'Nsz.mat');
load(DataFolder);
% PA(:,1:Nsz) = 0;
Nsz = Nsz - 1;
DataFolder = fullfile(ParentFolder,'Nez.mat');
load(DataFolder);
% PA(:,Nez:end) = 0;
% Nez = 2450;
% % Fit the weight function
% weight = fit(Nc(:,2),at,'smoothingspline');

%% Basic parameters
% Sound speed [m/s]
vs = 1.5e3;
% sampling frequency [Hz]
fs = 180e6;
% timestep [ns]
dt = 1 / fs * 1e9;
% spatial stepsize [mm]
dr = vs * dt * 1e-6;
% A-scan number each roration
N_ascan = size(PA, 1);
% angle stepsize in each rotation
da = 2 * pi / N_ascan;
% transducer focal length [mm], NA and diameter [mm]
transducer.f = 15;
transducer.d = 8.5;
transducer.angle = asin(transducer.d/(2*transducer.f));
transducer.NA = transducer.d/(2*transducer.f);
% depth steps
z = dr * (1:size(PA, 2));

%% SAFT parameters
% depth from which SAFT is started [mm] 
zs = transducer.f * (1-cos(transducer.angle));
% A-lines number on each side plus the center of SAFT for each depth: from
% Nsz to (Nez-1)
Nm_saft = zeros(Nez-Nsz, 1);
% starting radius of SAFT
rs = rp + Nsz * dr;
%% SAFT 
% PA data after SAFT
PA_saft = PA;
% Normalization Factor of SAFT
NF_saft = ones(size(PA));
% CF denominator
CF_denom = abs(PA).^2;
% PA = abs(hilbert(PA));
for iz = (Nsz+1):Nez
    for i_ascan = 1:N_ascan
        for di_saft = 1:(N_saft(iz-Nsz,1)-1)
            i_saft = i_ascan - di_saft;
            if i_saft > 0
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            else
                i_saft = N_ascan + i_saft;
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            end
            i_saft = i_ascan + di_saft;
            if i_saft <= N_ascan
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            else
                i_saft =  i_saft - N_ascan;
                PA_saft(i_saft, iz) = PA_saft(i_saft, iz) + PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft))));
                CF_denom(i_saft, iz) = CF_denom(i_saft, iz) + abs(PA(i_ascan, max(1,round(iz+time_delay(iz-Nsz,di_saft)))))^2;
                NF_saft(i_saft, iz) = NF_saft(i_saft, iz) + 1;
            end
        end
    end
end
% CF demonator = sum(abs(RF)^2) * N
CF_denom = CF_denom .* NF_saft;
% CF numerator
CF_numer = abs(PA_saft) .^2;
% CF calculation
CF = CF_numer ./ CF_denom;

PA_saft = PA_saft ./ NF_saft;
PA_saft_cf = PA_saft .* CF;
% Replace NaN values with 0
PA_saft_cf(isnan(PA_saft_cf)) = 0;

if normalization == 1
    for iz = (Nsz+1):Nez
        PA_saft_cf(:,iz) = PA_saft_cf(:,iz) / af(iz-Nsz,1);
    end
end

% Normalization of PA, PA_saft and PA_saft_cf, for image reconstruction
PA = PA / max(abs(PA(:)));
PA_saft = PA_saft / max(abs(PA_saft(:)));
PA_saft_cf = PA_saft_cf / max(abs(PA_saft_cf(:)));

figure; 
imagesc((1:N_ascan),z,PA'); 
colormap(cm);
% colorbar;
clim([-0.2, 0.2]);
% xlim([Nc1 Nc2]); ylim([Nc3 Nc4] * dr);
set(gca,'fontsize',14);
xlabel('N_{Ascan}','fontsize',18);
ylabel('z[mm]','fontsize',18);
title('Raw PA signal');

% Save the figure
if savefig == 1
file_name = 'raw_PA_signal.png';
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
file_name = 'raw_PA_signal.fig';
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
end

figure; 
imagesc((1:N_ascan),z,PA_saft'); 
colormap(cm);
% colorbar;
clim([-0.2, 0.2]);
% xlim([Nc1 Nc2]); ylim([Nc3 Nc4] * dr);
set(gca,'fontsize',14);
xlabel('N_{Ascan}','fontsize',18);
ylabel('z[mm]','fontsize',18);
title('PA signal after SAFT');

% Save the figure
if savefig == 1
file_name = 'PA_saft.png';
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
file_name = 'PA_saft.fig';
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
end

figure; 
imagesc((1:N_ascan),z,PA_saft_cf'); 
colormap(cm);
% colorbar;
clim([-0.2, 0.2]);
% xlim([Nc1 Nc2]); ylim([Nc3 Nc4] * dr);
set(gca,'fontsize',14);
xlabel('N_{Ascan}','fontsize',18);
ylabel('z[mm]','fontsize',18);
title('PA signal after SAFT+CF');

% Save the figure
if savefig == 1
file_name = 'PA_saft_cf.png';
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
file_name = 'PA_saft_cf.fig';
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
end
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
file_name = ['raw_PA_recon_db=',num2str(db1),'.png'];
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
file_name = ['raw_PA_recon_db=',num2str(db1),'.fig'];
full_file_path = fullfile(BackupFolder, file_name);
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
if savefig == 1
file_name = ['PA_saft_recon_db=',num2str(db2),'.png'];
full_file_path = fullfile(BackupFolder, file_name);
saveas(gcf, full_file_path);
file_name = ['PA_saft_recon_db=',num2str(db2),'.fig'];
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
    file_name = ['PA_saft_cf_recon_db=',num2str(db3),'.png'];
    full_file_path = fullfile(BackupFolder, file_name);
    saveas(gcf, full_file_path);
    file_name = ['PA_saft_cf_recon_db=',num2str(db3),'.fig'];
    full_file_path = fullfile(BackupFolder, file_name);
    saveas(gcf, full_file_path);
    % file_name = 'PA_saft_cf_recon.tiff';
    % full_file_path = fullfile(backupfolder, file_name);
    % saveas(gcf, full_file_path);
    clim([0 cs]);
    file_name = ['PA_saft_cf_recon_db=',num2str(db3),'cs=',num2str(cs),'.png'];
    full_file_path = fullfile(BackupFolder, file_name);
    saveas(gcf, full_file_path);
    file_name = ['PA_saft_cf_recon_db=',num2str(db3),'cs=',num2str(cs),'.fig'];
    full_file_path = fullfile(BackupFolder, file_name);
    saveas(gcf, full_file_path);
end


