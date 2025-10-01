% PA SAFT code tested on Sitai's wire phantom data (should be? confirm)
% Modified from C:\Users\Admin\OneDrive - Washington University in St.
% Louis\MATLAB codes\SAFT\20231107SAFT\SAFT_pa_1_mFile_test_1.m
clear;
close all;
filenumber_step = 10;
filenumber_start = 50;
filenumber_end = 300;
SaveFolder = fullfile(pwd, 'orig_data');
% PAFolder = 'C:\Users\wlk9\OneDrive - Washington University in St. Louis\experiment data\20231201Sitai';
PAFolder = '/Users/wanglukai/Library/CloudStorage/OneDrive-WashingtonUniversityinSt.Louis/experiment data/20231201Sitai';
filename = '112221';
N = 2500; N_ascan = 1000;
PA_sum = zeros(N, N_ascan);
for filenumber = filenumber_start:filenumber_step:filenumber_end
    tmp = ReadFilePAUS(PAFolder,filenumber,filename);
    % Cropping
    PA = tmp{1}(1:N,:);
    PA_sum = PA_sum + PA;
    PA_sum(1:200, :) = 0;
    save(fullfile(SaveFolder, ['PA_', num2str(filenumber),'.mat']), 'PA');
end
PA = PA_sum;
save(fullfile(SaveFolder, 'PA_sum.mat'), 'PA');