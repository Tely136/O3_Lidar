clc; clearvars;
root_dir = "C:\Users\tely1\PhD";

% DIAL Processing Functions 
addpath(genpath(fullfile(root_dir, "O3_Lidar\")));

% Signal Analysis and Modeling Functions
addpath(genpath(fullfile(root_dir, "signal_analysis\")));
%%
overwrite   = true; %[control:checkbox:9a06]{"position":[15,19]}
process_all = true; %[control:checkbox:6890]{"position":[15,19]}
start_day       = datetime(datetime("2026-01-01", "InputFormat", "uuuu-MM-dd"), "InputFormat", "uuuu-MM-dd"); %[control:datePicker:8a9f]{"position":[28,79]}
end_day         = datetime(datetime("2026-12-31", "InputFormat", "uuuu-MM-dd"), "InputFormat", "uuuu-MM-dd"); %[control:datePicker:4f06]{"position":[28,79]}
data_path       = fullfile(root_dir, "lidar_signals/ccny/");
result_path     = fullfile(root_dir, "o3_processed_data/ccny/");
log_path        = fullfile(root_dir, "o3_processed_data/ccny/");

log_file        = fullfile(log_path, "o3_process.log");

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

folders = dir(data_path);
folders = folders([folders.isdir]);

for i = 1:size(folders, 1)
    tmp_folder = folders(i).name;

    try
        folder_date = datetime(tmp_folder, "InputFormat", "uuuuMMdd", "Format", "uuuuMMdd");
    catch
        continue
    end

    if (folder_date >= start_day && folder_date <= end_day) | process_all
        
        output_filename = sprintf("o3_processed_%04d%02d%02d.mat", year(folder_date), month(folder_date), day(folder_date));
        if ~overwrite==true && exist(fullfile(result_path, output_filename), "file")
            fprintf("%s already processed\n", output_filename);
            continue
        end

        fprintf("processing %s\n", tmp_folder);

        try
            out = process(fullfile(data_path, tmp_folder), fullfile(result_path, output_filename));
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

ND_plot(times_avg,z_km_vec,q_nr_plt,[0 120],[0 5],"Time (UTC)","Altitude (km)", "ppb", "Ozone Mixing Ratio NR",12)
ND_plot(times_avg,z_km_vec,q_fr_plt,[0 120],[0 10],"Time (UTC)","Altitude (km)", "ppb", "Ozone Mixing Ratio FR",12)
ND_plot(times_avg,z_km_vec,q_merge_plt,[0 120],[0 10],"Time (UTC)","Altitude (km)", "ppb", "Ozone Mixing Ratio FR-NR Merge",12)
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

pc_on_fr =  out.pc_on_fr(:,profile_id);
pc_off_fr = out.pc_off_fr(:,profile_id);
pc_on_nr =  out.pc_on_nr(:,profile_id);
pc_off_nr = out.pc_off_nr(:,profile_id);

% TODO: is it necessary to use the magnitude. need to understand negative values
u_profiles = abs([u_plt.uNO3_DET(:,profile_id) u_plt.uNO3_SAT(:,profile_id) u_plt.uNO3_BKG(:,profile_id) u_plt.O3(:,profile_id) u_plt.RAYLEIGH(:,profile_id) u_total_plt]);
u_profiles(u_profiles <= 0) = NaN;

u_relative = u_profiles ./ abs(N_plt) .* 100;
u_relative(N_plt <= 0,:) = NaN;
u_mixing = u_profiles ./ out.Na(:,profile_id) .* 1e9;

figure;
set(gcf,"Position",[100 100 2000 1000]);

subplot(1,2,1)
h = semilogx(u_relative,z_km_vec,"LineWidth",1.2);
h(6).LineStyle = "--";
xlim([1e-2 2e3]);
ylim([0 10]);
xlabel("Ozone Number Density Uncertainty (%)");
ylabel("Altitude (km)");
legend("Detection","Saturation","Background","Ozone cross section","Rayleigh extinction","PC subtotal","Location","westoutside","FontSize",10);
grid on;

subplot(1,2,2)
h = semilogx(u_mixing,z_km_vec,"LineWidth",1.2);
h(6).LineStyle = "--";
xlim([1e-2 1e3]);
ylim([0 10]);
xlabel("Ozone Mixing Ratio Uncertainty (ppb)");
ylabel("Altitude (km)");
legend("Detection","Saturation","Background","Ozone cross section","Rayleigh extinction","PC subtotal","Location","eastoutside","FontSize",10);
grid on;

sgtitle(sprintf("PC %s Uncertainty | Profile %d | %s",upper(uncertainty_range),profile_id,string(out.times_avg(profile_id))));

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline","rightPanelPercent":18.6}
%---
%[control:checkbox:9a06]
%   data: {"defaultValue":false,"label":"overwrite","run":"Nothing"}
%---
%[control:checkbox:6890]
%   data: {"defaultValue":false,"label":"process_all","run":"Nothing"}
%---
%[control:datePicker:8a9f]
%   data: {"defaultValue":"2026-09-15","displayFormat":"uuuu-MM-dd","label":"Date picker","run":"Nothing"}
%---
%[control:datePicker:4f06]
%   data: {"defaultValue":"2026-10-15","displayFormat":"uuuu-MM-dd","label":"Date picker","run":"Nothing"}
%---
%[control:dropdown:11a3]
%   data: {"defaultValue":"\"an\"","itemLabels":["Analog","Photon Counting","AN-PC Merge"],"items":["\"an\"","\"pc\"","\"mg\""],"label":"plt","run":"Section"}
%---
%[control:slider:a903]
%   data: {"defaultValue":1,"label":"Profile ID","max":8,"maxLinkedVariable":"n_profiles","min":1,"run":"Section","runOn":"ValueChanged","step":1}
%---
%[control:dropdown:a904]
%   data: {"defaultValue":"\"merged\"","itemLabels":["NR","FR","FR-NR Merged"],"items":["\"nr\"","\"fr\"","\"merged\""],"label":"PC range","run":"Section"}
%---
