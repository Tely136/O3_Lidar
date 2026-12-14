function u = uNO3_P_X_NC(Pon, Poff, u_on, u_off, dsigma, dz, cp, vertical_correlation)
    % Eq. 32 ('none') or Eqs. 36/43 ('full'); independent ON/OFF channels.

    u = NaN(size(Pon));

    for profile = 1:size(Pon,2)
        for k = 1:size(Pon,1)
            filter = cp{k};
            coefficients = filter(:,2);
            half_width = (numel(coefficients) - 1) / 2;

            if k - half_width < 1 || k + half_width > size(Pon,1)
                continue;
            end

            bins = k - half_width:k + half_width;
            on  = Pon(bins,profile);
            off = Poff(bins,profile);
            uncertainty_on = u_on(bins,profile);
            uncertainty_off = u_off(bins,profile);

            if any(~isfinite(on) | ~isfinite(off) | on <= 0 | off <= 0 | ~isfinite(uncertainty_on) | ~isfinite(uncertainty_off))
                continue;
            end

            relative_uncertainty = (uncertainty_on ./ on).^2 + (uncertainty_off ./ off).^2;

            if strcmp(vertical_correlation,'independent')
                filtered_uncertainty = sqrt(sum(coefficients.^2 .* relative_uncertainty));

            elseif strcmp(vertical_correlation, 'full')
                filtered_uncertainty = sum(coefficients .* sqrt(relative_uncertainty));

            else
                error("invalid vertical correlation")
                
            end

            u(k,profile) = filtered_uncertainty ./ (2 .* abs(dsigma(k,profile)) .* dz);
        end
    end
end
