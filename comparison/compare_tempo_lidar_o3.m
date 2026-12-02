clc; clearvars;
%%
comparison_dir = fileparts(mfilename("fullpath"));
root_dir = fileparts(comparison_dir);
addpath(genpath(fullfile(root_dir, "proc_functions")));

data_dir = "D:\data"; %[control:filebrowser:9b60]{"position":[12,21]}
glass_data_dir = dir(fullfile(data_dir,"glass/ccny/*.hdf"));
tempo_data_dir = dir(fullfile(data_dir,"tempo/o3/*.nc"));
cache_file = fullfile(comparison_dir, "tempo_lidar_comparison_ccny.mat");

colocate_params.lat                = 40.8216; %[control:editfield:5956]{"position":[38,45]}
colocate_params.lon                = -73.9479; %[control:editfield:4f74]{"position":[38,46]}

colocate_params.max_distance_m     = 10000; %[control:editfield:8ffb]{"position":[38,43]}
colocate_params.max_sza            = 80; %[control:editfield:778f]{"position":[38,40]}
colocate_params.max_vza            = 80; %[control:editfield:1330]{"position":[38,40]}
colocate_params.max_cld_frac       = 0.5; %[control:editfield:9b40]{"position":[38,41]}
colocate_params.max_fit_rms        = 3; %[control:editfield:96c8]{"position":[38,39]}
colocate_params.max_avg_residuals  = 0.3; %[control:editfield:2302]{"position":[38,41]}
colocate_params.min_exit_status    = 1; %[control:editfield:85ba]{"position":[38,39]}
colocate_params.max_exit_status    = 99; %[control:editfield:15d5]{"position":[38,40]}
%%
if isempty(tempo_data_dir) || isempty(glass_data_dir)
    error("TEMPO ozone files and CCNY GLASS lidar files are required under %s.", data_dir)
end

% Rebuild the paired data when the input files or matching settings change.
cache_key.version = 3; % Increment when the matching logic changes.
cache_key.tempo_files = tempo_data_dir;
cache_key.glass_files = glass_data_dir;
cache_key.colocate_params = colocate_params;

cached = struct;
if isfile(cache_file)
    cached = load(cache_file);
end

if isfield(cached, "cache_key") && isequal(cached.cache_key, cache_key) %[output:group:244025f0]
    tempo_lidar_table = cached.tempo_lidar_table;
    fprintf("Using %d cached TEMPO-Lidar pairs.\n", height(tempo_lidar_table)) %[output:8c1f2657]
else
    tempo_lidar_table = match_tempo_files(tempo_data_dir, glass_data_dir, colocate_params);
    if ~isempty(tempo_lidar_table)
        tempo_lidar_table = sortrows(tempo_lidar_table, "time");
    end

    temp_cache_file = tempname(comparison_dir) + ".mat";
    save(temp_cache_file, "cache_key", "tempo_lidar_table");
    movefile(temp_cache_file, cache_file, "f");
end %[output:group:244025f0]
if isempty(tempo_lidar_table)
    disp("No TEMPO-Lidar pairs found.")
    return
end
%%
first_time = tempo_lidar_table.time(1);
last_time = tempo_lidar_table.time(end);

all_months = datetime(first_time.Year,first_time.Month,1,'TimeZone','UTC'):calmonths(1):datetime(last_time.Year,last_time.Month,1,'TimeZone','UTC');
n_months = numel(all_months);
fig_dir = fullfile(comparison_dir, "output");
if ~isfolder(fig_dir)
    mkdir(fig_dir)
end

for i = 1:n_months
    current_month = all_months(i);

    figname = sprintf("tempo_lidar_comparison_ccny_%02i_%i.png",month(current_month),year(current_month));

    rows = tempo_lidar_table.time >= current_month & tempo_lidar_table.time < current_month + calmonths(1);
    temp_table = tempo_lidar_table(rows,:);

    if isempty(temp_table)
        continue
    end

    tempo_data = cell2mat(temp_table.tempo_data);
    glass_data = cell2mat(temp_table.glass_data);

    n = size(temp_table,1);
    tempo_o3 = NaN(24,n);
    tempo_o3_apriori = NaN(24,n);

    tempo_alt = NaN(24,n);
    tempo_alt_bounds = NaN(24,2,n);

    for j = 1:size(temp_table,1)


    % 
    % tempo_o3 = [tempo_data.o3_prof];
    % tempo_o3_apriori = [tempo_data.o3_prof_apriori];
    % 
    % tempo_alt = [tempo_data.alt];
    % tempo_alt_bounds = [tempo_data.alt_bounds];
    end

%     [p,s] = polyfit(g(:,1),g(:,2),1);
%     a = sprintf("slope = %.3f\nintercept = %.3f\nR^2 = %.3f", p(1),p(2),s.rsquared);
% 
%     f = figure('Visible','off');
%     scatter(g(:,1),g(:,2), 25, g(:,3))
%     hold on
%     plot(g(:,1), g(:,1).*p(1) + p(2), 'LineWidth', 2)
%     hold off
%     c = colorbar;
%     grid on
%     annotation('textbox',[.13 .7 .22 .2], 'String',a, 'FitBoxToText','on')
%     title(sprintf("TEMPO-Lidar Partial Ozone Column Comparison %02i-%i", month(current_month), year(current_month)))
%     xlabel('TEMPO Partial Ozone Column (DU)')
%     ylabel('Lidar Partial Ozone Column (DU)')
%     c.Label.String = "Altitude (km)";
% 
%     saveas(f, fullfile(fig_dir,figname));
%     close(f)
end
%%
function matches = match_tempo_files(files, glass_files, params)
    n_files = numel(files);
    rows = cell(n_files,1);
    glass_cache = containers.Map('KeyType','char','ValueType','any');

    glass_dates = extractBetween(string({glass_files.name}), "ny_", "z_");
    glass_dates = datetime(glass_dates, "InputFormat","uuuuMMdd't'HHmmss","TimeZone","UTC");
    glass_days = dateshift(glass_dates, "start", "day");

    pool = gcp;
    batch_size = 2 * pool.NumWorkers;

    % Print from the running script between parallel batches.
    progress_chars = show_progress(0, n_files, 0);
    drawnow
    for first = 1:batch_size:n_files
        last = min(first + batch_size - 1, n_files);

        % for i = first:last
        parfor i = first:last
            rows{i} = match_tempo_file(files(i), glass_files, glass_days, glass_cache, params);
        end

        progress_chars = show_progress(last, n_files, progress_chars);
        drawnow
    end

    matches = vertcat(table(), rows{~cellfun('isempty', rows)});
end

function row = match_tempo_file(file, glass_files, glass_days, glass_cache, params)
    row = [];

    parts = strsplit(file.name, "_");
    tempo_date = datetime(parts(5), "InputFormat","uuuuMMdd'T'HHmmssZ","TimeZone","UTC");
    same_day = find(glass_days == dateshift(tempo_date, "start", "day"));

    if isempty(same_day)
        return
    end

    tempo_file = string(fullfile(file.folder, file.name));
    tempo_data = tempo_o3_colocate(tempo_file, params);

    if isempty(tempo_data.o3_prof)
        return
    end

    for j = 1:numel(same_day)
        glass_file = glass_files(same_day(j));
        glass_path = fullfile(glass_file.folder, glass_file.name);
        
        if ~isKey(glass_cache,glass_path)
            glass_cache(glass_path) = read_glass(glass_path,true);
        end

        glass_data = glass_cache(glass_path);
        glass_idx = find(glass_data.time_start < tempo_data.time & glass_data.time_stop > tempo_data.time, 1);

        if isempty(glass_idx)
            continue
        end

        % glass_NO3 = glass_data.NO3(glass_idx,:)';
        % glass_NO3(glass_NO3 < 0) = NaN;
        % glass_du = convert_du(glass_NO3, glass_data.alt, tempo_data.alt_bounds .* 1e3);

        row = table(tempo_data.time, {tempo_data}, {glass_data}, 'VariableNames', {'time','tempo_data','glass_data'});
        return
    end
end

function count = show_progress(index, total, previous_count)
    % Keep each update in the same Live Editor output.
    message = sprintf('%d out of %d', index, total);
    count = numel(message);

    if index == total
        message = [message newline];
    end
    fprintf('%s%s', repmat(char(8), 1, previous_count), message);
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[control:filebrowser:9b60]
%   data: {"browserType":"Folder","defaultValue":"\"\"","label":"","run":"Nothing"}
%---
%[control:editfield:5956]
%   data: {"defaultValue":0,"label":"lat","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:4f74]
%   data: {"defaultValue":0,"label":"lon","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:8ffb]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:778f]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:1330]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:9b40]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:96c8]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:2302]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:85ba]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[control:editfield:15d5]
%   data: {"defaultValue":0,"label":"distance_threshold","run":"Nothing","valueType":"Double"}
%---
%[output:8c1f2657]
%   data: {"dataType":"text","outputData":{"text":"Using 216 cached TEMPO-Lidar pairs.\n","truncated":false}}
%---
