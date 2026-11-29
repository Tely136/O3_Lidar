clc;clearvars;
%%
root_dir = "C:\Users\tely1\PhD";
addpath(genpath(fullfile(root_dir, "O3_Lidar\")));

data_path = fullfile("C:\Users\tely1\PhD\lidar_signals\ccny"); %[control:filebrowser:70e4]{"position":[22,61]}

dates = datetime("2022-01-01", "InputFormat", "uuuu-MM-dd"):datetime("2027-01-01", "InputFormat", "uuuu-MM-dd"); %[control:datePicker:551c]{"position":[9,60]} %[control:datePicker:93cd]{"position":[61,112]}

for i = 1:length(dates)
    download_ccny_lidar_data(dates(i),data_path)
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[control:filebrowser:70e4]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:datePicker:551c]
%   data: {"defaultValue":"2026-10-01","displayFormat":"dd-MMM-uuuu","label":"dates","run":"Nothing"}
%---
%[control:datePicker:93cd]
%   data: {"defaultValue":"2026-10-31","displayFormat":"dd-MMM-uuuu","label":"Date picker","run":"Nothing"}
%---
