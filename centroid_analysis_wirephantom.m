clear;
close all;
filenumber_step = 10;
filenumber_start = 50;
filenumber_end = 300;
filenumber = filenumber_start:filenumber_step:filenumber_end;
centroid_raw = zeros(numel(filenumber), 2);
centroid_saft = zeros(numel(filenumber), 2);
centroid_saftcf = zeros(numel(filenumber), 2);
% time delay multiplier
delay_multiplier = 1.5;
DataFolder = fullfile(pwd,'wire_phantom',num2str(delay_multiplier));
for i = 1:numel(filenumber)
    load(fullfile(DataFolder,['filtered_112221_', num2str(filenumber(i)),'.mat']));
    centroid_raw(i,1) = maxInfo.raw.i_ascan; centroid_raw(i,2) = maxInfo.raw.iz; 
    centroid_saft(i,1) = maxInfo.saft.i_ascan; centroid_saft(i,2) = maxInfo.saft.iz; 
    centroid_saftcf(i,1) = maxInfo.saftcf.i_ascan; centroid_saftcf(i,2) = maxInfo.saftcf.iz; 
end
centroidInfo.raw = centroid_raw;
centroidInfo.saft = centroid_saft;
centroidInfo.saftcf = centroid_saftcf;
save(fullfile(DataFolder, 'centroidInfo.mat'), 'centroidInfo');
