%% ========================================================================
%  run_cairo_campus_sim.m
%  Cairo University Faculty of Engineering MIMO-NOMA Campus Simulation
%
%  Features:
%    - Automatic OpenStreetMap (OSM) building footprint fetch via Overpass
%      API (Method 1, base MATLAB webread) with local .mat cache & offline
%      fallback (no extra toolboxes required).
%    - 3GPP TR 38.901 Urban Macro (UMa) path loss for h_BS = 25 m, 3.5 GHz.
%    - Real OSM indoor/outdoor detection: 15 dB avg O2I building loss
%      (+/- 4.4 dB std) & multi-floor h_UT in {1.5, 4.5, 7.5, 10.5} m.
%    - Real 2D ray-building intersection for LOS vs. NLOS shadowing.
%    - Spatial ULA steering (Rician LOS / Rayleigh NLOS) + imperfect CSI.
%    - Calls your imported functions: psoClustering, evalTheta, clusterUsers,
%      beamform, objAndGrad, armijoStep, lbfgsDirection, clusterRate, getOpt
%      (and optionally powerAllocSCA if CVX is installed).
%    - Plots smooth satellite spectral efficiency heatmaps (bps/Hz) for
%      Proposed Error-Aware MIMO-NOMA vs. Wang et al. (2022) baseline.
% ========================================================================
clear; clc; close all;

%% ===================== 0. PRE-FLIGHT FILE CHECK =========================
req_funcs = {'psoClustering', 'evalTheta', 'clusterUsers', 'beamform', ...
             'objAndGrad', 'armijoStep', 'lbfgsDirection', 'clusterRate', 'getOpt'};
missing = req_funcs(cellfun(@(f) exist(f, 'file') == 0, req_funcs));
if ~isempty(missing)
    error('Missing required functions on MATLAB path: %s\nRun cd() to your project folder first.', ...
          strjoin(missing, ', '));
end

%% ===================== 1. EXACT CAMPUS GEOMETRY =========================
BS_lat = 30.027644;
BS_lon = 31.211218;

% Polygon 1 (Main Campus East Block)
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

% Polygon 2 (West Block)
poly2 = [ ...
    30.024397, 31.210793;
    30.024275, 31.209630;
    30.025665, 31.209339;
    30.025774, 31.210602];

% Local WGS84 tangent-plane metric conversion around BS (ENU meters)
lat_rad       = deg2rad(BS_lat);
m_per_deg_lat = 111132.92 - 559.82*cos(2*lat_rad) + 1.175*cos(4*lat_rad);
m_per_deg_lon = 111412.84*cos(lat_rad) - 93.5*cos(3*lat_rad);

toX   = @(lon) (lon - BS_lon) * m_per_deg_lon;
toY   = @(lat) (lat - BS_lat) * m_per_deg_lat;
toLon = @(x)   BS_lon + x / m_per_deg_lon;
toLat = @(y)   BS_lat + y / m_per_deg_lat;

p1_x = toX(poly1(:, 2));  p1_y = toY(poly1(:, 1));
p2_x = toX(poly2(:, 2));  p2_y = toY(poly2(:, 1));

%% ===================== 2. SIMULATION PARAMETERS =========================
% --- RF & 3GPP TR 38.901 UMa Campus Link Budget (Egypt 5G n78) ---
h_BS         = 25.0;       % Base station height (m) -> 3GPP UMa
fc_GHz       = 3.5;        % Carrier frequency (GHz)
B_Hz         = 20e6;       % Channel bandwidth (Hz)
Ptot_dBm     = 43.0;       % Total BS transmit power (43 dBm = 20 W macro)
G_tx_dBi     = 6.0;        % South-facing sector antenna element gain (dBi)
N0_dBm_Hz    = -174.0;     % Thermal noise PSD (dBm/Hz)
NF_dB        = 9.0;        % UE receiver noise figure (dB)

% Convert power & noise consistently into Watts (optimal conditioning for objAndGrad)
sigma2_dBm   = N0_dBm_Hz + 10*log10(B_Hz) + NF_dB;   % ~ -91.99 dBm
sigma2_W     = 10^((sigma2_dBm - 30) / 10);          % Watts
Ptot_W       = 10^((Ptot_dBm   - 30) / 10);          % Watts

% --- Building O2I Loss & Shadowing (3GPP TR 38.901) ---
O2I_mean_dB  = 15.0;       % Concrete/brick + glass classroom average loss (dB)
O2I_std_dB   = 4.4;        % O2I penetration std dev (dB)
SF_LOS_dB    = 4.0;        % UMa LOS shadowing std dev (dB)
SF_NLOS_dB   = 6.0;        % UMa NLOS shadowing std dev (dB)
max_floors   = 4;          % Campus buildings 1..4 floors (h_UT = 1.5..10.5 m)
K_ric_out_dB = 9.0;        % Rician K-factor for outdoor LOS users (dB)
K_ric_in_dB  = 3.0;        % Rician K-factor for indoor LOS-facade users (dB)

% --- MIMO-NOMA Parameters (aligned with PDF Table 1) ---
N            = 4;          % BS antennas (set to 4 for sharper directional beams)
K            = 30;         % Active users per drop
S            = 15;         % Number of NOMA clusters
M            = 2;          % Max users per cluster
gamma        = 0.2;        % FTPC decay factor
eta_ut       = 0.5;        % Proposed CSI-error clustering penalty weight
sigma_e2     = 0.05;       % Normalized CSI error variance (PDF Table 1)
Gam          = 0.05;       % Minimum SIC SINR threshold (Step 3 SCA)
G            = 6;          % PSO swarm size (PDF Table 1: 6; 5 saves ~35% laptop time)
D            = 8;          % PSO iterations (PDF Table 1: 8; 6 saves ~35% laptop time)
theta_bounds = [0.01, 15]; % PSO search range for relative weight theta

% --- Monte Carlo & Heatmap Settings ---
num_mc       = 50;         % Monte Carlo drops (50 x 30 = 1,500 spatial samples)
base_seed    = 101;        % Reproducible Common Random Numbers seed
do_step3     = true;      % Set true to also run Step 3 powerAllocSCA (requires CVX)
grid_res_m   = 4.0;        % Heatmap spatial grid resolution (meters)
smooth_bw_m  = 25.0;       % Gaussian kernel smoothing bandwidth (meters)
osm_cache    = 'cairo_campus_osm_buildings.mat';
force_refetch_osm = false; % Set true to re-download OSM footprints

%% ===================== 3. FETCH REAL OSM BUILDINGS ======================
all_lats = [BS_lat; poly1(:,1); poly2(:,1)];
all_lons = [BS_lon; poly1(:,2); poly2(:,2)];
pad_deg  = 0.0005; % ~50 m padding around campus bbox
bbox     = [min(all_lats)-pad_deg, min(all_lons)-pad_deg, ...
            max(all_lats)+pad_deg, max(all_lons)+pad_deg];

buildings = loadOrFetchOSMBuildings(bbox, osm_cache, force_refetch_osm, toX, toY);
num_bldg  = numel(buildings);

% Detect if BS sits atop an OSM building (exclude that roof from LOS blockage)
bs_bldg_idx = 0;
for b = 1:num_bldg
    if inpolygon(0, 0, buildings(b).x, buildings(b).y)
        bs_bldg_idx = b;
        break;
    end
end

if num_bldg > 0
    fprintf('[OSM] Loaded %d campus building footprints (BS rooftop building idx: %d).\n', ...
            num_bldg, bs_bldg_idx);
else
    fprintf('[OSM] No building polygons available; falling back to statistical 3GPP UMa.\n');
end

%% ===================== 4. MONTE CARLO SIMULATION ========================
fprintf('\nRunning %d Monte Carlo drops (N=%d, K=%d, S=%d, M=%d, Ptot=%.0f dBm, h_BS=%.0f m)...\n', ...
        num_mc, N, K, S, M, Ptot_dBm, h_BS);

% Preallocate sample storage across all drops (Common Random Numbers)
all_x      = zeros(num_mc * K, 1);
all_y      = zeros(num_mc * K, 1);
all_in     = false(num_mc * K, 1);
all_los    = false(num_mc * K, 1);
all_p1     = false(num_mc * K, 1);
all_r_prop = zeros(num_mc * K, 1);
all_r_wang = zeros(num_mc * K, 1);
all_r_sca  = nan(num_mc * K, 1);

sumrate_prop = zeros(num_mc, 1);
sumrate_wang = zeros(num_mc, 1);
sumrate_sca  = nan(num_mc, 1);
max_chk_err  = 0;

has_cvx      = do_step3 && (exist('cvx_begin', 'file') > 0);
if do_step3 && ~has_cvx
    warning('do_step3=true requested, but CVX was not found on path. Skipping Step 3.');
end

% Precompute campus sampling bounding box in meters
xlim_samp = [min([p1_x; p2_x]), max([p1_x; p2_x])];
ylim_samp = [min([p1_y; p2_y]), max([p1_y; p2_y])];
t_start   = tic;

for mc = 1:num_mc
    rng(base_seed + mc, 'twister');

    % 4a. Sample K users uniformly over poly1 U poly2 (d_2D >= 10 m)
    [ux, uy, in_p1] = sampleCampusUsers(K, p1_x, p1_y, p2_x, p2_y, xlim_samp, ylim_samp);

    % 4b. Classify each user's indoor/outdoor and LOS/NLOS status using OSM buildings
    [is_in, is_los] = classifyUsersWithBuildings(ux, uy, buildings, bs_bldg_idx);

    % 4c. Generate 3GPP TR 38.901 UMa + O2I + ULA Rician/Rayleigh + Imperfect CSI channels
    [H_norm, kappa_sorted, perm] = generateCampusChannels( ...
        ux, uy, is_in, is_los, N, h_BS, fc_GHz, G_tx_dBi, sigma2_W, ...
        sigma_e2, O2I_mean_dB, O2I_std_dB, SF_LOS_dB, SF_NLOS_dB, ...
        max_floors, K_ric_out_dB, K_ric_in_dB);

    % Reorder user metadata to match descending channel-gain order of H_norm
    ux    = ux(perm);
    uy    = uy(perm);
    in_p1 = in_p1(perm);
    is_in = is_in(perm);
    is_los = is_los(perm);

    % 4d. Proposed Error-Aware Clustering + Robust Beamforming (Steps 1-2)
    ut_prop = struct('eta', eta_ut, 'kappa', kappa_sorted);
    [~, se_prop_check, info_prop] = psoClustering( ...
        H_norm, S, M, gamma, Ptot_W, G, D, theta_bounds, base_seed + 1e6 + mc, ut_prop);

    r_prop = computeUserRatesFTPC(H_norm, info_prop.clusters, info_prop.Phi, ...
                                  gamma, Ptot_W, S, kappa_sorted);
    max_chk_err = max(max_chk_err, abs(sum(r_prop) - se_prop_check));

    % 4e. Baseline: Wang et al. (2022) — error-unaware design, true imperfect-CSI evaluation
    ut_wang = struct('eta', 0, 'kappa', zeros(1, K));
    [~, ~, info_wang] = psoClustering( ...
        H_norm, S, M, gamma, Ptot_W, G, D, theta_bounds, base_seed + 1e6 + mc, ut_wang);

    r_wang = computeUserRatesFTPC(H_norm, info_wang.clusters, info_wang.Phi, ...
                                  gamma, Ptot_W, S, kappa_sorted);

    % 4f. Optional Step 3: Robust SCA Power Allocation (powerAllocSCA.m)
    r_sca = nan(K, 1);
    if has_cvx
        [r_sca, sr_sca] = runOptionalSCA(H_norm, info_prop.clusters, info_prop.Phi, ...
                                         kappa_sorted, Ptot_W, gamma, Gam);
        sumrate_sca(mc) = sr_sca;
    end

    % Store drop results
    idx_rng = (mc - 1)*K + (1:K);
    all_x(idx_rng)      = ux;
    all_y(idx_rng)      = uy;
    all_in(idx_rng)     = is_in;
    all_los(idx_rng)    = is_los;
    all_p1(idx_rng)     = in_p1;
    all_r_prop(idx_rng) = r_prop;
    all_r_wang(idx_rng) = r_wang;
    all_r_sca(idx_rng)  = r_sca;

    sumrate_prop(mc) = sum(r_prop);
    sumrate_wang(mc) = sum(r_wang);

    if mod(mc, 5) == 0 || mc == 1 || mc == num_mc
        elap = toc(t_start);
        eta_s = elap * (num_mc - mc) / mc;
        fprintf('  Drop %2d/%2d | Prop = %6.2f | Wang = %6.2f bps/Hz | Elapsed: %5.1fs | ETA: %5.1fs\n', ...
                mc, num_mc, mean(sumrate_prop(1:mc)), mean(sumrate_wang(1:mc)), elap, eta_s);
    end
end

fprintf('\n[Verify] Max rate conservation error vs. clusterRate.m: %.2e bps/Hz\n', max_chk_err);

%% ===================== 5. BUILD SMOOTH CAMPUS HEATMAP ===================
% Choose primary rate field for main map (SCA if enabled & mostly feasible, else Steps 1-2)
if has_cvx && mean(~isnan(all_r_sca)) > 0.8
    primary_rates = all_r_sca;
    primary_label = 'Proposed Robust MIMO-NOMA (Steps 1-3 SCA)';
else
    primary_rates = all_r_prop;
    primary_label = 'Proposed Error-Aware MIMO-NOMA (Steps 1-2)';
end

% Construct fine campus evaluation grid clipped to poly1 U poly2
gx_vec = xlim_samp(1):grid_res_m:xlim_samp(2);
gy_vec = ylim_samp(1):grid_res_m:ylim_samp(2);
[GX, GY] = meshgrid(gx_vec, gy_vec);
in_campus = inpolygon(GX, GY, p1_x, p1_y) | inpolygon(GX, GY, p2_x, p2_y);
g_x = GX(in_campus);
g_y = GY(in_campus);

% Classify each heatmap grid pixel as indoor or outdoor using OSM footprints
g_in = false(size(g_x));
for b = 1:num_bldg
    bx = buildings(b).x;  by = buildings(b).y;
    cand = (g_x >= buildings(b).xmin) & (g_x <= buildings(b).xmax) & ...
           (g_y >= buildings(b).ymin) & (g_y <= buildings(b).ymax);
    if any(cand)
        g_in(cand) = g_in(cand) | inpolygon(g_x(cand), g_y(cand), bx, by);
    end
end

% Separate indoor/outdoor Gaussian kernel smoothing preserves crisp building loss boundaries
valid_p = ~isnan(primary_rates);
Z_prop  = smoothCampusField(g_x, g_y, g_in, all_x(valid_p), all_y(valid_p), ...
                            all_in(valid_p), primary_rates(valid_p), smooth_bw_m, num_bldg > 0);
Z_wang  = smoothCampusField(g_x, g_y, g_in, all_x, all_y, ...
                            all_in, all_r_wang, smooth_bw_m, num_bldg > 0);
Z_diff  = Z_prop - Z_wang;

g_lat = toLat(g_y);
g_lon = toLon(g_x);

% Pack OSM building outlines into single NaN-separated vectors for fast geoplot
[bldg_lat_vec, bldg_lon_vec] = packBuildingOutlines(buildings);

%% ===================== 6. QUANTITATIVE SUMMARY ==========================
mean_sr_prop = mean(sumrate_prop);
mean_sr_wang = mean(sumrate_wang);
gain_pct     = 100 * (mean_sr_prop - mean_sr_wang) / max(mean_sr_wang, eps);

fprintf('\n================ CAIRO UNIVERSITY CAMPUS SUMMARY ================\n');
fprintf('  Monte Carlo Drops        : %d (%d total user realizations)\n', num_mc, num_mc * K);
fprintf('  BS Config                : h_BS = %.0f m, Ptot = %.0f dBm, fc = %.1f GHz, B = %.0f MHz\n', ...
        h_BS, Ptot_dBm, fc_GHz, B_Hz/1e6);
fprintf('  Indoor Fraction (OSM)    : %.1f%% | LOS Fraction: %.1f%%\n', ...
        100*mean(all_in), 100*mean(all_los));
fprintf('  System Sum Rate (Prop)   : %.3f bps/Hz (%.1f Mbps over %.0f MHz)\n', ...
        mean_sr_prop, mean_sr_prop * B_Hz / 1e6, B_Hz / 1e6);
fprintf('  System Sum Rate (Wang)   : %.3f bps/Hz (%.1f Mbps over %.0f MHz)\n', ...
        mean_sr_wang, mean_sr_wang * B_Hz / 1e6, B_Hz / 1e6);
fprintf('  Net Sum-Rate Gain        : %+.3f bps/Hz (%+.2f%%)\n', ...
        mean_sr_prop - mean_sr_wang, gain_pct);
if any(~all_in) && any(all_in)
    fprintf('  Mean User SE (Outdoor)   : %.3f bps/Hz (Prop) vs %.3f bps/Hz (Wang)\n', ...
            mean(all_r_prop(~all_in)), mean(all_r_wang(~all_in)));
    fprintf('  Mean User SE (Indoor)    : %.3f bps/Hz (Prop) vs %.3f bps/Hz (Wang)\n', ...
            mean(all_r_prop(all_in)),  mean(all_r_wang(all_in)));
end
fprintf('  Mean User SE (East Poly1): %.3f bps/Hz | (West Poly2): %.3f bps/Hz\n', ...
        mean(all_r_prop(all_p1)), mean(all_r_prop(~all_p1)));
if has_cvx && any(~isnan(sumrate_sca))
    fprintf('  System Sum Rate (SCA)    : %.3f bps/Hz (%d/%d feasible drops)\n', ...
            mean(sumrate_sca, 'omitnan'), sum(~isnan(sumrate_sca)), num_mc);
end
fprintf('=================================================================\n');

%% ===================== 7. PLOT SATELLITE HEATMAPS =======================
lat_lim = [min(all_lats) - 0.00035, max(all_lats) + 0.00035];
lon_lim = [min(all_lons) - 0.00045, max(all_lons) + 0.00045];

c_lo = min(Z_prop);
c_hi = max(Z_prop);
if c_hi <= c_lo, c_hi = c_lo + 0.1; end

% --- Figure 1: Full-Size Proposed Campus Spectral Efficiency Heatmap ---
fig1 = figure('Name', 'Cairo Univ Campus Spectral Efficiency Heatmap', ...
              'Color', 'w', 'Position', [80, 60, 960, 760]);
gx1 = geoaxes(fig1);
geobasemap(gx1, 'satellite');
hold(gx1, 'on');

geoscatter(gx1, g_lat, g_lon, 28, Z_prop, 's', 'filled', ...
           'MarkerFaceAlpha', 0.72, 'MarkerEdgeColor', 'none');

if ~isempty(bldg_lat_vec)
    geoplot(gx1, bldg_lat_vec, bldg_lon_vec, '-', 'Color', [0.95 0.95 0.95], 'LineWidth', 0.75);
end

% Campus polygon boundaries (closed loops)
geoplot(gx1, [poly1(:,1); poly1(1,1)], [poly1(:,2); poly1(1,2)], '-', 'Color', [0 1 1], 'LineWidth', 1.8);
geoplot(gx1, [poly2(:,1); poly2(1,1)], [poly2(:,2); poly2(1,2)], '-', 'Color', [0 1 1], 'LineWidth', 1.8);

% Base Station marker
geoscatter(gx1, BS_lat, BS_lon, 170, [1 0.1 0.1], '^', 'filled', ...
           'MarkerEdgeColor', 'w', 'LineWidth', 1.5);

colormap(gx1, turbo);
clim(gx1, [c_lo, c_hi]);
cb1 = colorbar(gx1);
cb1.Label.String   = 'Expected User Spectral Efficiency (bps/Hz)';
cb1.Label.FontSize = 11;
geolimits(gx1, lat_lim, lon_lim);
title(gx1, sprintf('%s\nCairo Univ. Faculty of Engineering (h_{BS}=%.0fm, P_{tot}=%.0fdBm, \\sigma_e^2=%.2f, MC=%d)', ...
      primary_label, h_BS, Ptot_dBm, sigma_e2, num_mc), 'FontSize', 11);

% --- Figure 2: Side-by-Side Comparison (Proposed vs. Net Gain over Wang) ---
fig2 = figure('Name', 'Proposed vs Wang et al. (2022) Campus Gain', ...
              'Color', 'w', 'Position', [100, 100, 1340, 620]);

% Left panel: Proposed SE
gxL = geoaxes(fig2, 'Position', [0.05, 0.10, 0.40, 0.80]);
geobasemap(gxL, 'satellite');
hold(gxL, 'on');
geoscatter(gxL, g_lat, g_lon, 16, Z_prop, 's', 'filled', ...
           'MarkerFaceAlpha', 0.72, 'MarkerEdgeColor', 'none');
if ~isempty(bldg_lat_vec)
    geoplot(gxL, bldg_lat_vec, bldg_lon_vec, '-', 'Color', [0.95 0.95 0.95], 'LineWidth', 0.6);
end
geoplot(gxL, [poly1(:,1); poly1(1,1)], [poly1(:,2); poly1(1,2)], '-', 'Color', [0 1 1], 'LineWidth', 1.5);
geoplot(gxL, [poly2(:,1); poly2(1,1)], [poly2(:,2); poly2(1,2)], '-', 'Color', [0 1 1], 'LineWidth', 1.5);
geoscatter(gxL, BS_lat, BS_lon, 130, [1 0.1 0.1], '^', 'filled', ...
           'MarkerEdgeColor', 'w', 'LineWidth', 1.3);
colormap(gxL, turbo);
clim(gxL, [c_lo, c_hi]);
cbL = colorbar(gxL);
cbL.Label.String = 'User Spectral Efficiency (bps/Hz)';
geolimits(gxL, lat_lim, lon_lim);
title(gxL, sprintf('Proposed Error-Aware (Sum Rate = %.2f bps/Hz)', mean_sr_prop));

% Right panel: Net Gain Delta R = R_Proposed - R_Wang
gxR = geoaxes(fig2, 'Position', [0.53, 0.10, 0.40, 0.80]);
geobasemap(gxR, 'satellite');
hold(gxR, 'on');
geoscatter(gxR, g_lat, g_lon, 16, Z_diff, 's', 'filled', ...
           'MarkerFaceAlpha', 0.74, 'MarkerEdgeColor', 'none');
if ~isempty(bldg_lat_vec)
    geoplot(gxR, bldg_lat_vec, bldg_lon_vec, '-', 'Color', [0.95 0.95 0.95], 'LineWidth', 0.6);
end
geoplot(gxR, [poly1(:,1); poly1(1,1)], [poly1(:,2); poly1(1,2)], '-', 'Color', [0 1 1], 'LineWidth', 1.5);
geoplot(gxR, [poly2(:,1); poly2(1,1)], [poly2(:,2); poly2(1,2)], '-', 'Color', [0 1 1], 'LineWidth', 1.5);
geoscatter(gxR, BS_lat, BS_lon, 130, [1 0.1 0.1], '^', 'filled', ...
           'MarkerEdgeColor', 'w', 'LineWidth', 1.3);
colormap(gxR, divergingBlueWhiteRed(256));
dmax = max(abs(Z_diff));
if dmax < 1e-4, dmax = 0.05; end
clim(gxR, [-dmax, dmax]);
cbR = colorbar(gxR);
cbR.Label.String = '\DeltaR = R_{Proposed} - R_{Wang} (bps/Hz)';
geolimits(gxR, lat_lim, lon_lim);
title(gxR, sprintf('Gain Over Wang et al. 2022 (%+.2f%% System Sum Rate)', gain_pct));

% Save full workspace summary for fast replotting later
save('cairo_campus_heatmap_results.mat', 'g_lat', 'g_lon', 'g_in', ...
     'Z_prop', 'Z_wang', 'Z_diff', 'sumrate_prop', 'sumrate_wang', ...
     'sumrate_sca', 'all_x', 'all_y', 'all_in', 'all_los', ...
     'all_r_prop', 'all_r_wang', 'buildings', 'poly1', 'poly2', 'BS_lat', 'BS_lon');
fprintf('Results saved to cairo_campus_heatmap_results.mat\n');


%% ========================================================================
%  LOCAL HELPER FUNCTIONS (Base MATLAB Only)
% ========================================================================

function buildings = loadOrFetchOSMBuildings(bbox, cache_file, force_refetch, toX, toY)
    if ~force_refetch && exist(cache_file, 'file') == 2
        tmp = load(cache_file, 'buildings');
        if isfield(tmp, 'buildings') && ~isempty(tmp.buildings)
            buildings = tmp.buildings;
            return;
        end
    end

    query = sprintf('[out:json][timeout:25];(way["building"](%.6f,%.6f,%.6f,%.6f);relation["building"](%.6f,%.6f,%.6f,%.6f););out geom;', ...
                    bbox(1), bbox(2), bbox(3), bbox(4), ...
                    bbox(1), bbox(2), bbox(3), bbox(4));

    mirrors = { ...
        'https://overpass-api.de/api/interpreter', ...
        'https://overpass.kumi.systems/api/interpreter', ...
        'https://maps.mail.ru/osm/tools/overpass/api/interpreter'};

    opts = weboptions('Timeout', 25, 'ContentType', 'json');
    resp = [];
    for m = 1:numel(mirrors)
        try
            fprintf('[OSM] Querying Overpass mirror %d/%d...\n', m, numel(mirrors));
            resp = webread(mirrors{m}, 'data', query, opts);
            if isstruct(resp) && isfield(resp, 'elements') && ~isempty(resp.elements)
                break;
            end
        catch ME
            fprintf('[OSM] Mirror %d failed (%s).\n', m, ME.message);
        end
    end

    buildings = struct('lat', {}, 'lon', {}, 'x', {}, 'y', {}, ...
                       'xmin', {}, 'xmax', {}, 'ymin', {}, 'ymax', {});

    if isempty(resp) || ~isstruct(resp) || ~isfield(resp, 'elements') || isempty(resp.elements)
        return;
    end

    elems = resp.elements;
    n_el  = numel(elems);
    cnt   = 0;

    for i = 1:n_el
        el = getItem(elems, i);
        if ~isstruct(el) || ~isfield(el, 'type')
            continue;
        end

        if strcmp(el.type, 'way') && isfield(el, 'geometry')
            [lats, lons] = extractGeomLatLon(el.geometry);
            [buildings, cnt] = appendBuilding(buildings, cnt, lats, lons, toX, toY);

        elseif strcmp(el.type, 'relation') && isfield(el, 'members')
            mems = el.members;
            for j = 1:numel(mems)
                mem = getItem(mems, j);
                if isstruct(mem) && isfield(mem, 'geometry')
                    is_outer = ~isfield(mem, 'role') || isempty(mem.role) || strcmp(mem.role, 'outer');
                    if is_outer
                        [lats, lons] = extractGeomLatLon(mem.geometry);
                        [buildings, cnt] = appendBuilding(buildings, cnt, lats, lons, toX, toY);
                    end
                end
            end
        end
    end

    if ~isempty(buildings)
        save(cache_file, 'buildings');
    end
end

function item = getItem(container, idx)
    if iscell(container)
        item = container{idx};
    else
        item = container(idx);
    end
end

function [lats, lons] = extractGeomLatLon(geom)
    lats = [];
    lons = [];
    if isempty(geom)
        return;
    end
    if isstruct(geom) && isfield(geom, 'lat') && isfield(geom, 'lon')
        lats = [geom.lat].';
        lons = [geom.lon].';
    elseif iscell(geom)
        ng = numel(geom);
        lats = nan(ng, 1);
        lons = nan(ng, 1);
        for k = 1:ng
            pt = geom{k};
            if isstruct(pt) && isfield(pt, 'lat') && isfield(pt, 'lon')
                lats(k) = pt.lat;
                lons(k) = pt.lon;
            end
        end
        ok = ~isnan(lats) & ~isnan(lons);
        lats = lats(ok);
        lons = lons(ok);
    end
end

function [buildings, cnt] = appendBuilding(buildings, cnt, lats, lons, toX, toY)
    if numel(lats) < 3
        return;
    end
    % Ensure closed polygon ring
    if lats(1) ~= lats(end) || lons(1) ~= lons(end)
        lats(end+1) = lats(1);
        lons(end+1) = lons(1);
    end
    bx = toX(lons);
    by = toY(lats);
    cnt = cnt + 1;
    buildings(cnt).lat  = lats;
    buildings(cnt).lon  = lons;
    buildings(cnt).x    = bx;
    buildings(cnt).y    = by;
    buildings(cnt).xmin = min(bx);
    buildings(cnt).xmax = max(bx);
    buildings(cnt).ymin = min(by);
    buildings(cnt).ymax = max(by);
end

function [ux, uy, in_p1] = sampleCampusUsers(K, p1_x, p1_y, p2_x, p2_y, xlim_s, ylim_s)
    ux    = zeros(K, 1);
    uy    = zeros(K, 1);
    in_p1 = false(K, 1);
    got   = 0;

    while got < K
        batch = max(200, 4 * (K - got));
        cx = xlim_s(1) + (xlim_s(2) - xlim_s(1)) * rand(batch, 1);
        cy = ylim_s(1) + (ylim_s(2) - ylim_s(1)) * rand(batch, 1);

        in1 = inpolygon(cx, cy, p1_x, p1_y);
        in2 = inpolygon(cx, cy, p2_x, p2_y);
        ok  = (in1 | in2) & (hypot(cx, cy) >= 10.0);

        idx = find(ok);
        take = min(numel(idx), K - got);
        if take > 0
            sel = idx(1:take);
            ux(got + (1:take))    = cx(sel);
            uy(got + (1:take))    = cy(sel);
            in_p1(got + (1:take)) = in1(sel);
            got = got + take;
        end
    end
end

function [is_in, is_los] = classifyUsersWithBuildings(ux, uy, buildings, bs_bldg_idx)
    K      = numel(ux);
    num_b  = numel(buildings);
    is_in  = false(K, 1);
    is_los = true(K, 1);

    if num_b == 0
        % Fallback if OSM buildings were unavailable: 3GPP UMa statistical model
        d2d   = hypot(ux, uy);
        p_los = min(18 ./ d2d, 1) .* (1 - exp(-d2d / 63)) + exp(-d2d / 63);
        is_los = rand(K, 1) < p_los;
        is_in  = rand(K, 1) < 0.65;
        return;
    end

    for k = 1:K
        xk = ux(k);
        yk = uy(k);

        % 1. Indoor check (is user inside any OSM building footprint?)
        in_bldg = 0;
        for b = 1:num_b
            if xk >= buildings(b).xmin && xk <= buildings(b).xmax && ...
               yk >= buildings(b).ymin && yk <= buildings(b).ymax
                if inpolygon(xk, yk, buildings(b).x, buildings(b).y)
                    is_in(k) = true;
                    in_bldg  = b;
                    break;
                end
            end
        end

        % 2. LOS check: does segment (0,0)->(xk,yk) intersect any intervening building?
        r_xmin = min(0, xk);  r_xmax = max(0, xk);
        r_ymin = min(0, yk);  r_ymax = max(0, yk);

        for b = 1:num_b
            if b == in_bldg || b == bs_bldg_idx
                continue;
            end
            if buildings(b).xmax < r_xmin || buildings(b).xmin > r_xmax || ...
               buildings(b).ymax < r_ymin || buildings(b).ymin > r_ymax
                continue;
            end
            if rayIntersectsPolygon(xk, yk, buildings(b).x, buildings(b).y)
                is_los(k) = false;
                break;
            end
        end
    end
end

function hit = rayIntersectsPolygon(rx, ry, px, py)
    % Vectorized segment-segment test between (0,0)->(rx,ry) and polygon edges
    x1 = px(1:end-1);  y1 = py(1:end-1);
    sx = px(2:end) - x1;
    sy = py(2:end) - y1;

    rxs = rx * sy - ry * sx;
    valid = abs(rxs) > 1e-12;
    if ~any(valid)
        hit = false;
        return;
    end

    t = (x1(valid) .* sy(valid) - y1(valid) .* sx(valid)) ./ rxs(valid);
    u = (x1(valid) .* ry        - y1(valid) .* rx       ) ./ rxs(valid);

    hit = any(t > 1e-3 & t < (1 - 1e-3) & u >= 0 & u <= 1);
end

function [H_norm, kappa_sorted, order] = generateCampusChannels( ...
        ux, uy, is_in, is_los, N, h_BS, fc_GHz, G_tx_dBi, sigma2_W, ...
        sigma_e2, O2I_mean_dB, O2I_std_dB, SF_LOS_dB, SF_NLOS_dB, ...
        max_floors, K_ric_out_dB, K_ric_in_dB)

    K     = numel(ux);
    ghat  = zeros(N, K);
    beta  = zeros(1, K);

    K_out = 10^(K_ric_out_dB / 10);
    K_in  = 10^(K_ric_in_dB  / 10);
    ant_idx = (0:N-1).';

    for k = 1:K
        d_2D = max(hypot(ux(k), uy(k)), 10.0);

        if is_in(k)
            fl   = randi([1, max_floors]);
            h_UT = 1.5 + 3.0 * (fl - 1);
            L_o2i = max(0.0, O2I_mean_dB + O2I_std_dB * randn());
        else
            h_UT  = 1.5;
            L_o2i = 0.0;
        end

        d_3D = hypot(d_2D, h_BS - h_UT);

        % 3GPP TR 38.901 UMa path loss (valid for d_2D < breakpoint ~560 m at 3.5 GHz)
        PL_LOS = 28.0 + 22.0*log10(d_3D) + 20.0*log10(fc_GHz);
        if is_los(k)
            PL_dB = PL_LOS;
            chi   = SF_LOS_dB * randn();
        else
            PL_NLOS_raw = 13.54 + 39.08*log10(d_3D) + 20.0*log10(fc_GHz) - 0.6*(h_UT - 1.5);
            PL_dB = max(PL_LOS, PL_NLOS_raw);
            chi   = SF_NLOS_dB * randn();
        end

        beta(k) = 10^((G_tx_dBi - PL_dB - L_o2i + chi) / 10);

        % Small-scale fading with south-facing ULA steering for LOS paths
        g_ray = (randn(N, 1) + 1j*randn(N, 1)) / sqrt(2);
        if is_los(k)
            sin_az = ux(k) / d_2D; % boresight points due south (-y) across campus
            a_ula  = exp(1j * pi * ant_idx * sin_az);
            Kr     = K_out;
            if is_in(k), Kr = K_in; end
            g_unit = sqrt(Kr / (Kr + 1)) * exp(1j*2*pi*rand()) * a_ula + ...
                     sqrt(1  / (Kr + 1)) * g_ray;
        else
            g_unit = g_ray;
        end

        ghat(:, k) = sqrt(1 - sigma_e2) * g_unit;
    end

    H_norm = (ghat .* sqrt(beta)) / sqrt(sigma2_W);
    kappa  = (sigma_e2 / sigma2_W) * beta;

    % Sort strictly descending by estimated channel gain (required by clusterUsers.m)
    [~, order]   = sort(sum(abs(H_norm).^2, 1), 'descend');
    H_norm       = H_norm(:, order);
    kappa_sorted = kappa(order);
end

function u_rates = computeUserRatesFTPC(H_norm, clusters, PhiAll, gamma, Ptot, S, kappa_sorted)
    % Per-user rate extractor matching clusterRate.m identically
    [N, K]  = size(H_norm);
    Pc      = Ptot / S;
    u_rates = zeros(K, 1);

    for n = 1:numel(clusters)
        idx = clusters{n};
        m   = numel(idx);
        if m == 0, continue; end

        Hc  = H_norm(:, idx);
        w   = exp(1j * PhiAll{n}(:)) / sqrt(N);
        g   = abs(Hc' * w).^2;
        kap = kappa_sorted(idx).';

        p = Pc * g.^(-gamma) / sum(g.^(-gamma));

        for l = 1:m
            interf = 0;
            for b = [1:l-1, l+1:m]
                if g(b) > g(l)
                    interf = interf + p(b) * g(l);
                end
            end
            I_err = kap(l) * Pc * S;
            sinr  = p(l) * g(l) / (1 + interf + I_err);
            u_rates(idx(l)) = log2(1 + sinr);
        end
    end
end

function [u_rates, total_rate] = runOptionalSCA(H_norm, clusters, PhiAll, kappa_sorted, Ptot, gamma, Gam)
    [N, K]     = size(H_norm);
    S          = numel(clusters);
    u_rates    = nan(K, 1);
    total_rate = nan;

    gc = cell(1, S);
    kc = cell(1, S);
    ords = cell(1, S);
    for n = 1:S
        idx = clusters{n};
        Hc  = H_norm(:, idx);
        w   = exp(1j * PhiAll{n}(:)) / sqrt(N);
        gn  = abs(Hc' * w).^2;
        kk  = kappa_sorted(idx).';
        [gc{n}, ords{n}] = sort(gn, 'descend');
        kc{n} = kk(ords{n});
    end

    try
        [pc, total_rate] = powerAllocSCA(gc, kc, Ptot, gamma, Gam);
        P_used = sum(cellfun(@sum, pc));
        u_rates = zeros(K, 1);
        for n = 1:S
            idx = clusters{n};
            ord = ords{n};
            gn  = gc{n};
            kk  = kc{n};
            pn  = pc{n};
            for l = 1:numel(gn)
                psi = 1 + kk(l) * P_used;
                if l > 1
                    psi = psi + gn(l) * sum(pn(1:l-1));
                end
                u_rates(idx(ord(l))) = log2(1 + pn(l) * gn(l) / psi);
            end
        end
    catch
        % Infeasible Gamma on this drop -> leave NaN
    end
end

function Z = smoothCampusField(gx, gy, g_in, sx, sy, s_in, s_val, bw_m, separate_io)
    Z = zeros(size(gx));
    if separate_io && sum(s_in) >= 10 && sum(~s_in) >= 10
        if any(g_in)
            Z(g_in) = gaussianKernelSmooth(gx(g_in), gy(g_in), sx(s_in), sy(s_in), s_val(s_in), bw_m);
        end
        if any(~g_in)
            Z(~g_in) = gaussianKernelSmooth(gx(~g_in), gy(~g_in), sx(~s_in), sy(~s_in), s_val(~s_in), bw_m);
        end
    else
        Z = gaussianKernelSmooth(gx, gy, sx, sy, s_val, bw_m);
    end
end

function z = gaussianKernelSmooth(gx, gy, sx, sy, sv, bw)
    % Chunked Nadaraya-Watson Gaussian smoother (low RAM, zero NaNs at edges)
    ng    = numel(gx);
    z     = zeros(ng, 1);
    inv2s = 1 / (2 * bw^2);
    chunk = 500;
    sx_r  = sx(:).';
    sy_r  = sy(:).';
    sv_c  = sv(:);

    for i1 = 1:chunk:ng
        i2 = min(i1 + chunk - 1, ng);
        d2 = (gx(i1:i2) - sx_r).^2 + (gy(i1:i2) - sy_r).^2;
        % Shift by min distance per pixel so far pixels never underflow to 0/0
        d2_min = min(d2, [], 2);
        W  = exp(-(d2 - d2_min) * inv2s);
        z(i1:i2) = (W * sv_c) ./ sum(W, 2);
    end
end

function [lat_vec, lon_vec] = packBuildingOutlines(buildings)
    if isempty(buildings)
        lat_vec = [];
        lon_vec = [];
        return;
    end
    total_pts = sum(arrayfun(@(b) numel(b.lat) + 1, buildings));
    lat_vec = nan(total_pts, 1);
    lon_vec = nan(total_pts, 1);
    pos = 1;
    for b = 1:numel(buildings)
        n = numel(buildings(b).lat);
        lat_vec(pos:pos+n-1) = buildings(b).lat;
        lon_vec(pos:pos+n-1) = buildings(b).lon;
        pos = pos + n + 1;
    end
end

function cmap = divergingBlueWhiteRed(n)
    half = floor(n / 2);
    t1   = linspace(0, 1, half).';
    t2   = linspace(0, 1, n - half).';
    low  = [0.15 + 0.85*t1, 0.35 + 0.65*t1, 0.85 + 0.15*t1]; % Blue -> White
    high = [1.00 - 0.15*t2, 1.00 - 0.85*t2, 1.00 - 0.85*t2]; % White -> Red
    cmap = [low; high];
end