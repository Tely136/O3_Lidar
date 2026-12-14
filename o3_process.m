clc; clearvars;

root_dir = "C:\Users\tely1\PhD";
data_path = "C:\Users\tely1\PhD\data"; %[control:filebrowser:2a7f]{"position":[13,38]}

addpath(genpath(fullfile(root_dir, "O3_Lidar\")));

% DIAL Processing Functions
% addpath(genpath(fullfile(root_dir, "O3_Lidar\proc_functions")));

% Signal Analysis and Modeling Functions
addpath(genpath(fullfile(root_dir, "signal_analysis\")));
%%
start_day       = datetime(datetime("2024-10-01", "InputFormat", "uuuu-MM-dd"), "InputFormat", "uuuu-MM-dd"); %[control:datePicker:8a9f]{"position":[28,79]}
end_day         = datetime(datetime("2024-10-31", "InputFormat", "uuuu-MM-dd"), "InputFormat", "uuuu-MM-dd"); %[control:datePicker:4f06]{"position":[28,79]}

signal_path       = fullfile(data_path, "te_dial/signals/");
result_path     = fullfile(root_dir, "O3_Lidar/test_result/");
log_path        = result_path;

log_file        = fullfile(log_path, "o3_process.log");
aerosol         = struct('start_km',1.2,'reference_km',6,'reference_beta',1.67e-7);

cloud_settings = struct('range_km',[0.5 10],'frame_length',11,'positive_threshold',0.01,'negative_threshold',0.01);

if ~exist(result_path, "dir")
    mkdir(result_path)
end

if ~exist(log_path, "dir")
    mkdir(log_path)
end

if ~exist(log_file, "file")
    fid = fopen(log_file, "a");
    if fid ~= -1
        fclose(fid);
    end
end

folders = dir(signal_path);
folders = folders([folders.isdir]);

for i = 1:size(folders, 1)
    tmp_folder = folders(i).name;

    try
        folderDate = datetime(tmp_folder, "InputFormat", "uuuuMMdd", "Format", "uuuuMMdd");
    catch
        continue
    end

    if folderDate >= start_day && folderDate <= end_day
        fprintf("processing %s\n", tmp_folder);
        output_filename = sprintf("o3_processed_%04d%02d%02d.mat", year(folderDate), month(folderDate), day(folderDate));

        try
            out = process(fullfile(signal_path, tmp_folder), fullfile(result_path, output_filename), aerosol, cloud_settings);
        catch ME
            warning("Processing failed for %s: %s", tmp_folder, ME.message);

            fid = fopen(log_file, "a");
            if fid ~= -1
                fprintf(fid, "%s | %s | %s | %s\n", char(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss")), tmp_folder, "FAILED", ME.message);
                fclose(fid);
            end
        end
    end
end
%%
plt = "mg"; %[control:dropdown:11a3]{"position":[7,11]}
switch plt
    case "an"
        q_nr_plt    = out.q_o3_an_nr;
        q_fr_plt    = out.q_o3_an_fr;
        q_merge_plt = out.q_o3_an_merged;
    case "pc"
        q_nr_plt    = out.q_o3_pc_nr;
        q_fr_plt    = out.q_o3_pc_fr;
        q_merge_plt = out.q_o3_pc_merged;
    case "mg"
        q_nr_plt    = out.q_o3_mg_nr;
        q_fr_plt    = out.q_o3_mg_fr;
        q_merge_plt = out.q_o3_mg_merged;
end

times_avg = out.times_avg;
z_km_vec = out.z_vec.*1e-3;

ND_plot(times_avg,z_km_vec,q_nr_plt,[0 120],[0 5],"Ozone Mixing Ratio NR","Altitude (km)", "ppb", "",12)
ND_plot(times_avg,z_km_vec,q_fr_plt,[0 120],[0 10],"Ozone Mixing Ratio FR","Altitude (km)", "ppb", "",12)
ND_plot(times_avg,z_km_vec,q_merge_plt,[0 120],[0 10],"Ozone Mixing Ratio FR-NR Merge","Altitude (km)", "ppb", "",12)
%%\ Uncertainty profiles
n_profiles = length(out.times_avg);
profile_id = 1; %[control:slider:a903]{"position":[14,15]}
uncertainty_range = "merged"; %[control:dropdown:a904]{"position":[21,29]}

profile_id = max(1,min(round(profile_id),n_profiles));
z_km_vec = out.z_vec(:).*1e-3;

switch uncertainty_range
    case "nr"
        u_plt       = out.pc_uncertainty_nr;
        u_total_plt = out.uNO3_nr(:,profile_id);
        N_plt       = out.N_o3_nr_pc(:,profile_id);
    case "fr"
        u_plt       = out.pc_uncertainty_fr;
        u_total_plt = out.uNO3_fr(:,profile_id);
        N_plt       = out.N_o3_fr_pc(:,profile_id);
    case "merged"
        u_plt       = out.pc_uncertainty_merged;
        u_total_plt = out.uNO3_pc_merged(:,profile_id);
        N_plt       = out.N_o3_pc_merged(:,profile_id);
end

pc_on_fr = out.pc_on_fr(:,profile_id);
pc_off_fr = out.pc_off_fr(:,profile_id);
pc_on_nr = out.pc_on_nr(:,profile_id);
pc_off_nr = out.pc_off_nr(:,profile_id);

% Plot component magnitudes on logarithmic axes; this is the PC subtotal.
% ? is it necessary to use the magnitude. need to understand negative values
u_profiles = abs([u_plt.DET(:,profile_id) u_plt.SAT(:,profile_id) u_plt.BKG(:,profile_id) u_plt.O3(:,profile_id) u_plt.RAYLEIGH(:,profile_id) u_total_plt]);
u_profiles(u_profiles <= 0) = NaN;

u_relative = u_profiles ./ abs(N_plt) .* 100;
u_relative(N_plt <= 0,:) = NaN;
u_mixing = u_profiles ./ out.Na(:,profile_id) .* 1e9;

figure;
set(gcf,"Position",[100 100 1000 650]);

subplot(1,2,1)
h = semilogx(u_relative,z_km_vec,"LineWidth",1.2);
h(6).LineStyle = "--";
xlim([0.01 300]);
ylim([0 10]);
xlabel("Ozone Number Density Uncertainty (%)");
ylabel("Altitude (km)");
legend("Detection","Saturation","Background","Ozone cross section","Rayleigh extinction","PC subtotal","Location","best","FontSize",10);
grid on;

subplot(1,2,2)
h = semilogx(u_mixing,z_km_vec,"LineWidth",1.2);
h(6).LineStyle = "--";
xlim([0.01 100]);
ylim([0 10]);
xlabel("Ozone Mixing Ratio Uncertainty (ppb)");
ylabel("Altitude (km)");
legend("Detection","Saturation","Background","Ozone cross section","Rayleigh extinction","PC subtotal","Location","best","FontSize",10);
grid on;

sgtitle(sprintf("PC %s Uncertainty | Profile %d | %s",upper(uncertainty_range),profile_id,string(out.times_avg(profile_id))));

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline","rightPanelPercent":18.6}
%---
%[control:filebrowser:2a7f]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:datePicker:8a9f]
%   data: {"defaultValue":"2026-09-15","displayFormat":"uuuu-MM-dd","label":"Date picker","run":"Nothing"}
%---
%[control:datePicker:4f06]
%   data: {"defaultValue":"2026-10-15","displayFormat":"uuuu-MM-dd","label":"Date picker","run":"Nothing"}
%---
%[control:dropdown:11a3]
%   data: {"defaultValue":"\"an\"","itemLabels":["an","pc","mg"],"items":["\"an\"","\"pc\"","\"mg\""],"label":"plt","run":"Section"}
%---
%[control:slider:a903]
%   data: {"defaultValue":1,"label":"Profile ID","max":15,"maxLinkedVariable":"n_profiles","min":1,"run":"Section","runOn":"ValueChanged","step":1}
%---
%[control:dropdown:a904]
%   data: {"defaultValue":"\"merged\"","itemLabels":["NR","FR","Merged"],"items":["\"nr\"","\"fr\"","\"merged\""],"label":"PC range","run":"Section"}
%---
