clc; clearvars;
%%
root_dir = "C:\Users\tely1\PhD\O3_Lidar";
comparison_dir = fullfile(root_dir,"comparison");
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

if isfield(cached, "cache_key") && isequal(cached.cache_key, cache_key) %[output:group:5154698c]
    tempo_lidar_table = cached.tempo_lidar_table;
    fprintf("Using %d cached TEMPO-Lidar pairs.\n", height(tempo_lidar_table)) %[output:4d457ff9]
else
    tempo_lidar_table = match_tempo_files(tempo_data_dir, glass_data_dir, colocate_params);
    if ~isempty(tempo_lidar_table)
        tempo_lidar_table = sortrows(tempo_lidar_table, "time");
    end

    temp_cache_file = tempname(comparison_dir) + ".mat";
    save(temp_cache_file, "cache_key", "tempo_lidar_table");
    movefile(temp_cache_file, cache_file, "f");
end %[output:group:5154698c]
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

   glass_o3 = NaN(24,n);
   glass_o3_ak = NaN(24,n);

    for j = 1:size(temp_table,1)
       tempo_data_temp = tempo_data(j);
       glass_data_temp = glass_data(j);
    
       tempo_o3(:,j) = tempo_data_temp.o3_prof;
       tempo_o3_apriori(:,j) = tempo_data_temp.o3_prof_apriori;
       tempo_alt(:,j) = tempo_data_temp.alt;
       tempo_alt_bounds(:,:,j) = tempo_data_temp.alt_bounds;
    
       glass_no3 = glass_data_temp.o3_prof;
       glass_no3(glass_no3<=0) = NaN;

       glass_o3_du = convert_du(glass_no3, glass_data_temp.alt, tempo_alt_bounds(:,:,j) .* 1e3);
       glass_o3_du(glass_o3_du<=0) = NaN;
       glass_o3(:,j) = glass_o3_du;

       valid = isfinite(glass_o3_du);
       delta = glass_o3_du - tempo_o3_apriori(:,j);
       delta(~valid) = 0;

       glass_o3_ak(:,j) = tempo_o3_apriori(:,j) + tempo_data_temp.o3_avg_kernel' * delta;
       glass_o3_ak(~valid,j) = NaN;
    end
    
    % glass_o3_vec = glass_o3(:);

    tempo_o3_vec = tempo_o3(:);
    glass_o3_vec = glass_o3_ak(:);

    valid = isfinite(glass_o3_vec) & isfinite(tempo_o3_vec);

    glass_o3_vec = glass_o3_vec(valid);
    tempo_o3_vec = tempo_o3_vec(valid);

    test_vals = linspace(0,max(glass_o3_vec),2);

    [p,s] = polyfit(glass_o3_vec, tempo_o3_vec, 1);
    annotation_str = sprintf("slope = %.3f\nintercept = %.3f\nR^2 = %.3f", p(1),p(2),s.rsquared);
    monthly_figname = sprintf("tempo_lidar_comparison_ccny_%02i_%i.png",month(current_month),year(current_month));

    f = figure('Visible','off');
    hold on
    plot(test_vals, test_vals .* p(1) + p(2), 'r', 'DisplayName','Regression line')
    plot(test_vals,test_vals, 'k--', 'DisplayName','1:1 line')
    sc = scatter(glass_o3_vec,tempo_o3_vec, 40, tempo_alt(valid));
    colormap('jet')
    hold off
    c = colorbar;
    c.Limits = [0 10];
    grid on
    annotation('textbox',[.13 .7 .22 .2], 'String',annotation_str, 'FitBoxToText','on')
    title(sprintf("TEMPO-Lidar Partial Ozone Column Comparison %02i-%i", month(current_month), year(current_month)))
    xlabel('Lidar Partial Ozone Column (DU)')
    ylabel('TEMPO Partial Ozone Column (DU)')
    c.Label.String = "Altitude (km)";
    legend('Location','southeast')

    sc.Annotation.LegendInformation.IconDisplayStyle = "off";

    exportgraphics(f, fullfile(fig_dir,monthly_figname), "Resolution",300);
    close(f)

    % for j = 1:n
    %     profile_figname = sprintf("tempo_lidar_comparison_ccny_%s.png",datetime(tempo_data(j).time,"Format","uuuuMMdd'T'HHmmss"));
    % 
    %     f = figure('Visible','off');
    %     plot(glass_o3_ak(:,j), tempo_alt(:,j),'-o','DisplayName','Lidar', 'LineWidth', 2)
    %     hold on
    %     plot(tempo_o3(:,j), tempo_alt(:,j),'-o','DisplayName','TEMPO', 'LineWidth', 2)
    %     hold off
    % 
    %     grid on
    %     title(sprintf("TEMPO-Lidar Ozone Profile Comparison %s", datetime(tempo_data(j).time,"Format","dd-MMM-uuuu HH:mm:ss")))
    %     xlabel('Partial Ozone Column (DU)')
    %     ylabel('Altitude (km)')
    %     legend('Location','northeast')
    % 
    %     ylim([0 10])
    % 
    %     exportgraphics(f, fullfile(fig_dir,"profiles",profile_figname), "Resolution", 300);
    %     close(f)
    % end

    % break;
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

        glass_data_temp = glass_cache(glass_path);
        glass_idx = find(glass_data_temp.time_start < tempo_data.time & glass_data_temp.time_stop > tempo_data.time, 1);

        if isempty(glass_idx)
            continue
        end

        glass_data.o3_prof = glass_data_temp.NO3(glass_idx,:)';
        glass_data.alt = glass_data_temp.alt';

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
%[output:4d457ff9]
%   data: {"dataType":"text","outputData":{"text":"Using 216 cached TEMPO-Lidar pairs.\n","truncated":false}}
%---
