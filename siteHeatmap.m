function siteHeatmap(cfg, sf, xy, clusters)
% SITEHEATMAP  Coverage heat map of the site: per-link SNR (dB) if the BS sent its
% full power Ptot to one user at that spot (path loss + shadowing, no fast fading).
% Overlays the BS and one drop of users, colored by NOMA cluster.
%   cfg      : siteConfig() struct
%   sf       : shadowing field from makeShadowField
%   xy       : 2 x K user positions (m), same order as the clusters' indices
%   clusters : 1 x S cell array of user index vectors (optional)
    if nargin < 4, clusters = {}; end

    [X, Y] = meshgrid(sf.x, sf.y);
    PL  = pathLossDb(hypot(X, Y), cfg);
    snr = cfg.Ptot_dBm - PL - sf.S - cfg.noise_dBm;      % dB
    snr(hypot(X, Y) > cfg.R_m) = NaN;                     % outside the coverage disc

    S = numel(clusters);
    if S > 0, cols = hsv(max(S, 2)); end
    geo = isfinite(cfg.lat0) && isfinite(cfg.lon0) && exist('geoaxes', 'file') == 2;

    figure;
    if geo
        % meters -> degrees (small-area approximation)
        m2lat = @(y) cfg.lat0 + y / 111320;
        m2lon = @(x) cfg.lon0 + x / (111320 * cosd(cfg.lat0));
        gax = geoaxes; hold(gax, 'on');
        geoscatter(gax, m2lat(Y(:)), m2lon(X(:)), 30, snr(:), 'filled', 'MarkerFaceAlpha', 0.45);
        geobasemap(gax, 'satellite');
        for n = 1:S
            idx = clusters{n};
            geoscatter(gax, m2lat(xy(2, idx)), m2lon(xy(1, idx)), 70, cols(n, :), 'filled', ...
                       'MarkerEdgeColor', 'w');
        end
        geoscatter(gax, cfg.lat0, cfg.lon0, 160, 'k', '^', 'filled', 'MarkerEdgeColor', 'w');
        cb = colorbar(gax);
    else
        imagesc(sf.x, sf.y, snr, 'AlphaData', ~isnan(snr));
        set(gca, 'YDir', 'normal'); axis equal tight; hold on;
        for n = 1:S
            idx = clusters{n};
            plot(xy(1, idx), xy(2, idx), 'o', 'MarkerSize', 8, 'MarkerFaceColor', cols(n, :), ...
                 'MarkerEdgeColor', 'w', 'LineWidth', 1);
        end
        plot(0, 0, 'k^', 'MarkerSize', 12, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w');
        xlabel('x (m)'); ylabel('y (m)');
        cb = colorbar;
    end
    if exist('turbo', 'file') == 2, colormap(turbo); else, colormap(jet); end
    cb.Label.String = 'Per-link SNR at full power (dB)';
    title(sprintf('%s site, %.1f GHz, P_{tot} = %d dBm, shadowing %g dB (colored dots = NOMA clusters)', ...
          cfg.scenario, cfg.fc_GHz, cfg.Ptot_dBm, cfg.sigma_sh_dB));
end
