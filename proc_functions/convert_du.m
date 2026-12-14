function o3_col = convert_du(lidar_o3,prof_alt,alt_bins)
    arguments
        lidar_o3         % ozone number density profile [m^-3]
        prof_alt    % altitude profile [m]
        alt_bins    % upper and lower altitude bin [m]
    end

    n_alt = size(alt_bins,1);
    o3_col = NaN(n_alt,1);

    lidar_o3_edge = interp1(prof_alt, lidar_o3, alt_bins);

    for i = 1:n_alt
        lower_alt = alt_bins(i,2);
        upper_alt = alt_bins(i,1);

        idx = prof_alt > lower_alt & prof_alt < upper_alt;

        % if isempty(find(idx,1))
        %     continue
        % end

        alt_temp = [lower_alt; prof_alt(idx); upper_alt];
        lidar_o3_temp = [lidar_o3_edge(i,2); lidar_o3(idx); lidar_o3_edge(i,1)];

        o3_col(i) = trapz(alt_temp, lidar_o3_temp);
    end

    o3_col = o3_col ./ (2.68678e20);
end