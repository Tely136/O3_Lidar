clc; clearvars;

addpath(genpath("proc_functions"));
%%
data_path = "C:\Users\tely1\PhD\data"; %[control:filebrowser:66d3]{"position":[13,38]}
ccny_data_path = fullfile(data_path,"te_dial/o3/*.mat");
glass_data_path = fullfile(data_path,"glass/ccny/*.hdf");

ccny_dir = dir(ccny_data_path);
glass_dir = dir(glass_data_path);

ccny_filedates = parse_ccny_filename(string({ccny_dir.name}));
glass_filedates = parse_glass_filename(string({glass_dir.name}));
%%
date = datetime("2024-10-31", "InputFormat", "uuuu-MM-dd"); %[control:datePicker:40e6]{"position":[8,59]}

ccny_file_idx  = find(ccny_filedates == date,1);
glass_file_idx = find(glass_filedates == date,1);

if isempty(ccny_file_idx)
    error("No ccny data found for %s.", string(date));
end

if isempty(glass_file_idx)
    error("No glass data found for %s.", string(date));
end

ccny_data  = load(fullfile(ccny_dir(ccny_file_idx).folder, ccny_dir(ccny_file_idx).name));
glass_data = read_glass(fullfile(glass_dir(glass_file_idx).folder, glass_dir(glass_file_idx).name));
%%
%[text] load ccny data
o3_prof_ccny    = ccny_data.N_o3_pc_merged;
o3_u_ccny       = ccny_data.uNO3_pc_merged;
alt_ccny        = ccny_data.z;
time_ccny       = ccny_data.times_avg;
resolution_ccny = ccny_data.resolution_fwhm_fr';
%%
%[text] load glass\_data
o3_prof_glass    = glass_data.NO3';
o3_u_glass       = glass_data.u_NO3_C';
alt_glass        = glass_data.alt';
time_glass       = glass_data.time;
resolution_glass = glass_data.resolution_fwhm';
%%
plots(o3_prof_ccny, o3_u_ccny, alt_ccny, time_ccny, resolution_ccny, "CCNY");
plots(o3_prof_glass, o3_u_glass, alt_glass, time_glass, resolution_glass, "GLASS");
figure;
plot(alt_ccny.*1e-3, resolution_ccny(:,1),'DisplayName','ccny')
hold on
plot(alt_glass.*1e-3, resolution_glass(:,1),'DisplayName','glass')
hold off
xlim([0 10])
xlabel("Altitude (km)")
ylabel("Resolution (m)")
title("GLASS Vertical Resolution")
legend
grid on
%%
function plots(o3,o3_u,alt,time,resolution,title_string)
    figure("Position",[0 0 1500 1000]);
    tiledlayout(1,3)
    sgtitle(title_string)
    nexttile
    imagesc(time, alt.*1e-3,o3)
    xlabel("Time")
    ylabel("Altitude (m)")
    title("Ozone Number Density (m^-3)")
    colorbar
    clim([0 2e18])
    set(gca, 'YDir','normal')
    ylim([0 10])
    
    nexttile
    imagesc(time, alt.*1e-3,o3_u)
    xlabel("Time")
    ylabel("Altitude (m)")
    title("Ozone Number Density Uncertainty (m^-3)")
    colorbar
    clim([0 5e17])
    set(gca, 'YDir','normal')
    ylim([0 10])
    set(gca,'ColorScale','log')
    
    nexttile
    imagesc(time,alt.*1e-3, resolution)
    xlabel("Time")
    ylabel("Altitude (m)")
    title("Vertical Resolution (m)")
    colorbar
    clim([0 1500])
    set(gca, 'YDir','normal')
    ylim([0 10])
    % set(gca,'ColorScale','log')
    
    colormap('jet')
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[control:filebrowser:66d3]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:datePicker:40e6]
%   data: {"defaultValue":"2024-10-31","displayFormat":"uuuu-MM-dd","label":"Date picker","run":"Section"}
%---
