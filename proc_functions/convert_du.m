function o3_col = convert_du(NO3,prof_alt,alt_bins)
    arguments
        NO3         % ozone number density profile [m^-3]
        prof_alt    % altitude profile [m]
        alt_bins    % upper and lower altitude bin [m]
    end

    n_alt = size(alt_bins,1);
    o3_col = NaN(n_alt,1);

    for i = 1:n_alt
        lower_alt = alt_bins(i,2);
        upper_alt = alt_bins(i,1);

        idx = prof_alt >= lower_alt & prof_alt < upper_alt;
        o3_col(i) = trapz(prof_alt(idx), NO3(idx));
    end

    o3_col = o3_col ./ (2.68678e20);
end