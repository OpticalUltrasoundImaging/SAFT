function RF_Sum=ReadFileOutputPA(ParentFolder,filenumber,filename,signalLength)

% ParentFolder='H:\data\20230607 sample';
% filenumber=149;
% filename='102138';
    skip_bit_num=signalLength*1000*8*(filenumber-1);
    Upperbond = 1;
    fid = fopen(fullfile(ParentFolder,[filename,'PA.bin']),'r','l'); %Open the data
    fseek(fid, skip_bit_num, 'bof');
    RF_Sum = fread(fid,[signalLength,1000] ,'double'); %Put the data in Matrix, it was save as a 16 bit integer
    
    fclose(fid);
end 