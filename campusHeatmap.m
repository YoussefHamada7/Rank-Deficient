% CAMPUSHEATMAP  Received-power (or SNR) heat map over the two campus polygons.
% Needs in the same folder: siteConfig.m, pathLossDb.m, makeShadowField.m
clear; clc;

%% 1. Campus geometry (latitude, longitude)
BS_lat = 30.027644;
BS_lon = 31.211218;
poly1 = [ ...
    30.027478, 31.211580;
    30.027567, 31.212333;
    30.025695, 31.212733;
    30.025693, 31.213012;
    30.024698, 31.213277;
    30.024634, 31.211533;
    30.024009, 31.211588;
    30.023987, 31.211292;
    30.026122, 31.210977];
poly2 = [ ...
    30.024397, 31.210793;
    30.024275, 31.209630;
    30.025665, 31.209339;
    30.025774, 31.210602];

%% 2. Radio assumptions  (EDIT: replace with the real site data)
cfg = siteConfig();
cfg.scenario    = 'UMa';      % 'UMa' rooftop macro, 'UMi' street-level small cell
cfg.fc_GHz      = 3.5;        % carrier frequency
cfg.hBS         = 25;         % antenna height above ground (m)
cfg.hUT         = 1.5;        % user height (m)
cfg.Ptot_dBm    = 43;         % transmit power (dBm)
cfg.dmin_m      = 35;         % distances below this are clamped (UMa model limit)
cfg.sigma_sh_dB = 6;          % shadowing std (dB)
cfg.decorr_m    = 50;         % shadowing decorrelation distance (m)
ant_gain_dBi    = 0;          % antenna gain toward the campus (0 = omnidirectional)
quantity        = 'snr';    % 'power' = received power (dBm), 'snr' = SNR (dB)
step_m          = 5;          % map resolution (m)
seed            = 1;          % random shadowing realization

%% 3. Local metric coordinates (x east, y north, meters from the BS)
ll2x = @(lon) (lon - BS_lon) * 111320 * cosd(BS_lat);
ll2y = @(lat) (lat - BS_lat) * 111320;
P1 = [ll2x(poly1(:,2)), ll2y(poly1(:,1))];
P2 = [ll2x(poly2(:,2)), ll2y(poly2(:,1))];
allx = [P1(:,1); P2(:,1)];   ally = [P1(:,2); P2(:,2)];
cfg.R_m    = ceil(max(hypot(allx, ally)) / 10) * 10 + 50;   % shadow field must cover the campus
cfg.grid_m = 10;

%% 4. Grid and campus mask
xg = floor(min(allx)/step_m)*step_m : step_m : ceil(max(allx)/step_m)*step_m;
yg = floor(min(ally)/step_m)*step_m : step_m : ceil(max(ally)/step_m)*step_m;
[X, Y] = meshgrid(xg, yg);
inside = inpolygon(X, Y, P1(:,1), P1(:,2)) | inpolygon(X, Y, P2(:,1), P2(:,2));

%% 5. Model: path loss + correlated shadowing
rng(seed);
sf  = makeShadowField(cfg);
sh  = interp2(sf.x, sf.y, sf.S, X, Y, 'linear', 0);
PL  = pathLossDb(hypot(X, Y), cfg);
Prx = cfg.Ptot_dBm + ant_gain_dBi - PL - sh;                % received power (dBm)
switch quantity
    case 'power', Z = Prx;                   lab = 'Received power (dBm)';
    case 'snr',   Z = Prx - cfg.noise_dBm;   lab = 'SNR (dB)';
    otherwise, error('quantity must be ''power'' or ''snr''.');
end
Z(~inside) = NaN;
fprintf('%s over the campus: min %.1f, median %.1f, max %.1f\n', lab, min(Z(:)), median(Z(:), 'omitnan'), max(Z(:)));

%% 6. Plot (satellite basemap if available, otherwise plain meters)
if exist('turbo', 'file') == 2, cmap = turbo(256); else, cmap = jet(256); end
figure;
if exist('geoaxes') > 0 %#ok<EXIST>
    lat = BS_lat + Y / 111320;   lon = BS_lon + X / (111320 * cosd(BS_lat));
    gax = geoaxes;  hold(gax, 'on');
    geoscatter(gax, lat(inside), lon(inside), 25, Z(inside), 'filled', 'MarkerFaceAlpha', 0.7);
    geobasemap(gax, 'satellite');
    geoplot(gax, [poly1(:,1); poly1(1,1)], [poly1(:,2); poly1(1,2)], 'w-', 'LineWidth', 1.5);
    geoplot(gax, [poly2(:,1); poly2(1,1)], [poly2(:,2); poly2(1,2)], 'w-', 'LineWidth', 1.5);
    geoscatter(gax, BS_lat, BS_lon, 160, 'k', '^', 'filled', 'MarkerEdgeColor', 'w');
    colormap(gax, cmap);  cb = colorbar(gax);
else
    imagesc(xg, yg, Z, 'AlphaData', ~isnan(Z));
    set(gca, 'YDir', 'normal');  axis equal tight;  hold on;
    plot([P1(:,1); P1(1,1)], [P1(:,2); P1(1,2)], 'k-', 'LineWidth', 1.5);
    plot([P2(:,1); P2(1,1)], [P2(:,2); P2(1,2)], 'k-', 'LineWidth', 1.5);
    plot(0, 0, 'k^', 'MarkerSize', 12, 'MarkerFaceColor', 'w');
    xlabel('x east of BS (m)');  ylabel('y north of BS (m)');
    colormap(cmap);  cb = colorbar;
end
cb.Label.String = lab;
title(sprintf('Campus %s (%s, %.1f GHz, %g dBm, h_{BS} = %g m)', lower(lab(1:end-6)), ...
      cfg.scenario, cfg.fc_GHz, cfg.Ptot_dBm, cfg.hBS));

%% 7. Google Earth file (campus-clipped overlay)
writeCampusKMZ('campus_map', xg, yg, Z, inside, step_m, BS_lat, BS_lon, poly1, poly2, lab);

function writeCampusKMZ(outDir, xg, yg, Z, inside, step_m, lat0, lon0, poly1, poly2, lab)
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    lo = min(Z(:));  hi = max(Z(:));
    idx = 1 + round(255 * (Z - lo) / max(hi - lo, eps));
    idx(~inside | isnan(idx)) = 1;
    if exist('turbo', 'file') == 2, cm = turbo(256); else, cm = jet(256); end
    imwrite(flipud(ind2rgb(idx, cm)), fullfile(outDir, 'heat.png'), 'Alpha', flipud(0.75 * double(inside)));
    m2lat = @(y) lat0 + y / 111320;
    m2lon = @(x) lon0 + x / (111320 * cosd(lat0));
    h = step_m / 2;
    f = fopen(fullfile(outDir, 'doc.kml'), 'w');
    fprintf(f, '<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2"><Document>\n');
    fprintf(f, ['<GroundOverlay><name>%s</name><description>Blue = %.1f, red = %.1f</description>' ...
                '<Icon><href>heat.png</href></Icon><LatLonBox><north>%.7f</north><south>%.7f</south>' ...
                '<east>%.7f</east><west>%.7f</west></LatLonBox></GroundOverlay>\n'], ...
            lab, lo, hi, m2lat(yg(end)+h), m2lat(yg(1)-h), m2lon(xg(end)+h), m2lon(xg(1)-h));
    fprintf(f, ['<Placemark><name>Base station</name><Point><coordinates>%.7f,%.7f,0</coordinates>' ...
                '</Point></Placemark>\n'], lon0, lat0);
    for P = {poly1, poly2}
        p = [P{1}; P{1}(1, :)];
        fprintf(f, '<Placemark><name>Campus boundary</name><Style><LineStyle><color>ff00ffff</color><width>3</width></LineStyle></Style><LineString><coordinates>');
        fprintf(f, '%.7f,%.7f,0 ', [p(:, 2), p(:, 1)].');
        fprintf(f, '</coordinates></LineString></Placemark>\n');
    end
    fprintf(f, '</Document></kml>\n');
    fclose(f);
    zip(fullfile(outDir, 'campus_map'), {'doc.kml', 'heat.png'}, outDir);
    movefile(fullfile(outDir, 'campus_map.zip'), fullfile(outDir, 'campus_map.kmz'), 'f');
    fprintf('Wrote %s\n', fullfile(outDir, 'campus_map.kmz'));
end
