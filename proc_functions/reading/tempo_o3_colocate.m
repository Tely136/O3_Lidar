function result = tempo_o3_colocate(file,params)

    result = struct;
    result.o3_prof = NaN(24,0);
    result.alt = NaN(24,0);
    result.alt_bounds = NaN(24,2,0);
    result.time = NaT(1,0,'TimeZone','UTC');

    tempo_lat = ncread(file, "/geolocation/latitude");
    tempo_lon = ncread(file, "/geolocation/longitude");

    distance_m = distance(params.lat,params.lon,tempo_lat,tempo_lon,wgs84Ellipsoid);
    distance_valid = distance_m <= params.max_distance_m;

    distance_valid_idx = find(distance_valid);
    if isempty(distance_valid_idx)
        return
    end

    [r,c] = ind2sub(size(tempo_lat),distance_valid_idx);

    row = min(r);
    col = min(c);
    count = [max(r)-row+1 max(c)-col+1];
    temp_data = read_tempo_o3(file,row,col,count);
    idx = sub2ind(count,r-row+1,c-col+1);

    cld_frac_valid = temp_data.cld_frac(idx) <= params.max_cld_frac;
    sza_valid      = temp_data.sza(idx) <= params.max_sza;
    vza_valid      = temp_data.vza(idx) <= params.max_vza;
    qa_valid       = temp_data.fit_rms(idx) <= params.max_fit_rms & temp_data.avg_residuals(idx) <= params.max_avg_residuals & temp_data.exit_status(idx) >= params.min_exit_status & temp_data.exit_status(idx) <= params.max_exit_status;
    idx_valid = find(cld_frac_valid & sza_valid & vza_valid & qa_valid);

    if isempty(idx_valid)
        return
    end

    [~,idx_closest] = min(distance_m(distance_valid_idx(idx_valid)));
    idx_closest = idx_valid(idx_closest);

    result.o3_prof               = ncread(file, "/product/ozone_profile",[1 r(idx_closest) c(idx_closest)], [24 1 1]);
    result.o3_prof_apriori       = ncread(file, "/support_data/ozone_apriori_profile",[1 r(idx_closest) c(idx_closest)], [24 1 1]);

    result.o3_avg_kernel = ncread(file, "/support_data/ozone_averaging_kernel",[1 1 r(idx_closest) c(idx_closest)], [24 24 1 1]) .* 1e-4;
    result.alt           = ncread(file, "/support_data/ozone_profile_altitude",[1 r(idx_closest) c(idx_closest)], [24 1 1]);
    result.alt_bounds    = ncread(file, "/support_data/ozone_profile_altitude_bounds",[1 1 r(idx_closest) c(idx_closest)], [2 24 1 1]).';
    result.time = datetime(ncread(file, "/geolocation/time",c(idx_closest),1),'ConvertFrom','epochtime','Epoch','1980-01-06','TimeZone','UTC');

    nan_cols = all(isnan(result.o3_prof),1);

    result.o3_prof(:,nan_cols) = [];
    result.alt(:,nan_cols) = [];
    result.alt_bounds(:,:,nan_cols) = [];
    result.time(nan_cols) = [];
end