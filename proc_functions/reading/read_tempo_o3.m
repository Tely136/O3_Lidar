function ds = read_tempo_o3(file,row,col,count)
    if nargin < 4
        count = [1 1];
        ds.lat = ncread(file, "/geolocation/latitude",[row col], count);
        ds.lon = ncread(file, "/geolocation/longitude",[row col], count);
    end
    % ds.time = ncread(file, "/geolocation/time",col,1);

    % ds.raa = ncread(file, "/geolocation/relative_azimuth_angle");
    ds.sza = ncread(file, "/geolocation/solar_zenith_angle",[row col], count);
    ds.vza = ncread(file, "/geolocation/viewing_zenith_angle",[row col], count);

    % ds.o3_prof = ncread(file, "/product/ozone_profile",[1 row col], [24 1 1]);
    % ds.o3_prof_error = ncread(file, "/product/ozone_profile_error");
    % ds.o3_prof_prec = ncread(file, "/product/ozone_profile_precision");

    % ds.o3_strat = ncread(file, "/product/stratosphere_ozone_column");
    % ds.o3_strat_error = ncread(file, "/product/stratosphere_ozone_error");
    % ds.o3_strat_prec = ncread(file, "/product/stratosphere_ozone_precision");

    % ds.o3_trop = ncread(file, "/product/troposphere_ozone_column");
    % ds.o3_trop_error = ncread(file, "/product/troposphere_ozone_error");
    % ds.o3_trop_prec = ncread(file, "/product/troposphere_ozone_precision");

    % ds.o3_col = ncread(file, "/product/total_ozone_column");
    % ds.o3_col_error = ncread(file, "/product/total_ozone_error");
    % ds.o3_col_prec = ncread(file, "/product/total_ozone_precision");

    % ds.cld_flag = ncread(file, "/support_data/cloud_flag");
    ds.cld_frac = ncread(file, "/support_data/eff_cloud_fraction",[row col], count);
    % ds.gnd_pix_quality = ncread(file, "/support_data/ground_pixel_quality_flag");

    % ds.o3_prof_apriori = ncread(file, "/support_data/ozone_apriori_profile");
    % ds.o3_prof_apriori_error = ncread(file, "/support_data/ozone_apriori_profile_error");
    % ds.o3_avg_kernel = ncread(file, "/support_data/ozone_averaging_kernel",[1 1 row col], [24 24 1 1]);

    % ds.o3_prof_alt = ncread(file, "/support_data/ozone_profile_altitude",[1 row col], [24 1 1]);
    % ds.o3_prof_alt_bound = ncread(file, "/support_data/ozone_profile_altitude_bounds",[1 1 row col], [2 24 1 1]);
    % ds.o3_prof_temperature = ncread(file, "/support_data/ozone_profile_temperature");

    ds.avg_residuals = reshape(ncread(file, "/qa_statistics/avg_residuals",[1 row col], [1 count]), count);
    ds.exit_status = ncread(file, "/qa_statistics/exit_status",[row col], count);
    ds.fit_rms = reshape(ncread(file, "/qa_statistics/fit_RMS",[1 row col], [1 count]), count);
end