clc; clearvars;

addpath(genpath("proc_functions\"));

data_dir = "C:\Users\tely1\PhD\o3_processed_data"; %[control:filebrowser:7bbf]{"position":[12,50]}
ccny_data_dir = dir(fullfile(data_dir,"ccny/"));
glass_data_dir = dir(fullfile(data_dir,"glass/"));
tempo_data_dir = dir(fullfile(data_dir,"tempo/"));

date   = datetime(datetime("2024-10-31", "InputFormat", "uuuu-MM-dd"),'Format','uuuuMMdd'); %[control:datePicker:06fb]{"position":[19,70]}
lat             = 40.8216; %[control:editfield:31ee]{"position":[19,26]}
lon             = -73.9479; %[control:editfield:49e0]{"position":[19,27]}
max_distance_m  = 10000; %[control:editfield:70e1]{"position":[19,24]}
max_sza         = 70; %[control:editfield:2c26]{"position":[19,21]}
max_vza         = 70; %[control:editfield:31c1]{"position":[19,21]}
max_cld_frac    = 1; %[control:editfield:14da]{"position":[19,20]}

max_time_min    = 30; %[control:editfield:5daf]{"position":[19,21]}

colocate_params.lat = lat;
colocate_params.lon = lon;

colocate_params.max_distance_m = max_distance_m;
colocate_params.max_sza = max_sza;
colocate_params.max_vza = max_vza;
colocate_params.max_cld_frac = max_cld_frac;
%%
%[text] load ccny
idx = find(contains(string({ccny_data_dir.name}), string(date)));
ccny_data = load(fullfile(ccny_data_dir(idx).folder, ccny_data_dir(idx).name));
%%
%[text] load glass
idx = find(contains(string({glass_data_dir.name}), string(date)));
glass_data = read_glass(fullfile(glass_data_dir(idx).folder, glass_data_dir(idx).name));
%%
%[text] load tempo
idx = find(contains(string({tempo_data_dir.name}), string(date)));
tempo_files = fullfile(string({tempo_data_dir(idx).folder}), string({tempo_data_dir(idx).name}));

% TODO: cache the co-location data
tempo_data = tempo_o3_colocate(tempo_files,colocate_params);
%%
%[text] find closest ccny and glass profiles to tempo
tempo_times = tempo_data.time;
ccny_times = ccny_data.times_avg';
glass_times = glass_data.time;

n_prof_tempo = length(tempo_times);
prof_id = 4; %[control:slider:768a]{"position":[11,12]}

O3_tempo = tempo_data.o3_prof(:,prof_id);
alt_tempo = tempo_data.alt(:,prof_id);
alt_bounds_tempo = tempo_data.alt_bounds(:,:,prof_id);

id_valid_ccny  = find(minutes(abs(tempo_times(prof_id) - ccny_times)) <= max_time_min);
id_valid_glass = find(minutes(abs(tempo_times(prof_id) - glass_times)) <= max_time_min);

[~,id_temp_ccny] = min(abs(tempo_times(prof_id) - ccny_times));
[~,id_temp_glass] = min(abs(tempo_times(prof_id) - glass_times));

id_ccny = id_valid_ccny(id_temp_ccny);
id_glass = id_valid_glass(id_temp_glass);
%%
NO3_ccny = ccny_data.N_o3_mg_merged(:,id_ccny);
alt_ccny = ccny_data.z_vec' .* 1e-3;

NO3_glass = glass_data.NO3(id_glass,:)';
NO3_glass(NO3_glass<0) = NaN;
alt_glass = glass_data.alt' .* 1e-3;
%%
%[text] convert lidar profiles to DU
% ccny_du = convert_du(NO3_ccny, alt_ccny, alt_tempo, alt_bounds_tempo);
% glass_du = convert_du(NO3_glass, alt_glass, alt_tempo, alt_bounds_tempo);

ccny_du = lidar_tempo_compare(ccny_data.N_o3_mg_merged, tempo_data.alt, ccny_data.z_vec.*1e-3,tempo_data.alt_bounds, tempo_data.time, ccny_data.times_avg); %[output:07302367]
glass_du = lidar_tempo_compare(glass_data.NO3, tempo_data.alt, glass_data.alt.*1e-3,tempo_data.alt_bounds, tempo_data.time, glass_data.time);

function o3_du = lidar_tempo_compare(no3_lidar,alt_tempo,alt_lidar,alt_bounds,tempo_time,lidar_time)
    max_time_min = 30;

    n_prof_tempo = size(alt_tempo,2);

    o3_du = NaN(size(alt_tempo));
    for i = 1:n_prof_tempo
        temp_alt_tempo = alt_tempo(:,i);
        temp_alt_bounds = alt_bounds(:,:,i);

        id_valid_lidar  = find(minutes(abs(tempo_time(i) - lidar_time)) <= max_time_min);
        [~,id_temp_lidar] = min(abs(tempo_time(i) - lidar_time));

        if isempty(id_valid_lidar)
            continue
        end

        id_lidar = id_valid_lidar(id_temp_lidar);

        temp_no3_lidar = no3_lidar(:,id_lidar);

        if isvector(alt_lidar)
            temp_alt_lidar = alt_lidar;
        else
            temp_alt_lidar = alt_lidar(:,id_lidar);
        end

        o3_du(:,i) = convert_du(temp_no3_lidar, temp_alt_lidar, temp_alt_tempo, temp_alt_bounds);
    end 
end
%%
figure;
plot(NO3_ccny,alt_ccny,'DisplayName','ccny')
hold on
plot(NO3_glass,alt_glass,'DisplayName','glass')
hold off
xlabel("ozone number density (m^-3)")
ylabel("altitude (km)")
xlim([0 2e18])
ylim([0 10])
grid on 
legend
figure;
plot(O3_tempo,alt_tempo, '-o','DisplayName','tempo');
hold on
plot(ccny_du, alt_tempo, '-o','DisplayName','ccny')
plot(glass_du, alt_tempo, '-o','DisplayName','glass')
hold off
xlabel("ozone (DU)")
ylabel("altitude (km)")
ylim([0 10])
legend
grid on

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[control:filebrowser:7bbf]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:datePicker:06fb]
%   data: {"defaultValue":"2024-10-31","displayFormat":"dd-MMM-uuuu","label":"date","run":"Section"}
%---
%[control:editfield:31ee]
%   data: {"defaultValue":0,"label":"lat","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:49e0]
%   data: {"defaultValue":0,"label":"lon","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:70e1]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:2c26]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:31c1]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:14da]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:5daf]
%   data: {"defaultValue":0,"label":"max_time_min","run":"Nothing","valueType":"Double"}
%---
%[control:slider:768a]
%   data: {"defaultValue":1,"label":"prof_id","max":7,"maxLinkedVariable":"n_prof_tempo","min":1,"run":"Section","runOn":"ValueChanged","step":1}
%---
%[output:07302367]
%   data: {"dataType":"error","outputData":{"errorType":"runtime","text":"Index exceeds the number of array elements. Index must not exceed 2.\n\nError in <a href=\"matlab:matlab.lang.internal.introspective.errorDocCallback('compare_ccny_glass_tempo>lidar_tempo_compare', 'C:\\Users\\tely1\\PhD\\O3_Lidar\\examples\\compare_ccny_glass_tempo.m', 95)\" style=\"font-weight:bold\">compare_ccny_glass_tempo>lidar_tempo_compare<\/a> (<a href=\"matlab: opentoline('C:\\Users\\tely1\\PhD\\O3_Lidar\\examples\\compare_ccny_glass_tempo.m',95,0)\">line 95<\/a>)\n        id_lidar = id_valid_lidar(id_temp_lidar);"}}
%---
