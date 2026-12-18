clear; clc; close all;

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

%% ===================== 2. SIMULATION & VISUAL SETTINGS ==================
% --- RF & 3GPP TR 38.901 UMa Campus Link Budget (Egypt 5G n78) ---
h_BS         = 25.0;       % Base station height (m) -> 3GPP UMa
fc_GHz       = 3.5;        % Carrier frequency (GHz)
B_Hz         = 20e6;       % Channel bandwidth (Hz)
Ptot_dBm     = 43.0;       % Total BS TX power (dBm)
G_tx_dBi     = 6.0;        % South-facing sector element gain (dBi)
N0_dBm_Hz    = -174.0;     % Thermal noise PSD (dBm/Hz)
NF_dB        = 9.0;        % UE receiver noise figure (dB)

sigma2_dBm   = N0_dBm_Hz + 10*log10(B_Hz) + NF_dB;   % ~ -91.99 dBm
sigma2_W     = 10^((sigma2_dBm - 30) / 10);          % Watts
Ptot_W       = 10^((Ptot_dBm   - 30) / 10);          % Watts

% --- Building O2I Loss & Shadowing (3GPP TR 38.901) ---
O2I_mean_dB  = 15.0;       % Concrete/brick + glass classroom avg loss (dB)
O2I_std_dB   = 4.4;        % O2I penetration std dev (dB)
SF_LOS_dB    = 4.0;        % UMa LOS shadowing std dev (dB)
SF_NLOS_dB   = 6.0;        % UMa NLOS shadowing std dev (dB)
max_floors   = 4;          % Indoor floors 1..4 -> h_UT in {1.5, 4.5, 7.5, 10.5} m
K_ric_out_dB = 9.0;        % Rician K-factor for outdoor LOS (dB)
K_ric_in_dB  = 3.0;        % Rician K-factor for indoor LOS-facade (dB)

% --- MIMO-NOMA Parameters ---
N            = 4;          % BS antennas
K            = 45;         % Active users per drop
S            = 15;         % Number of NOMA clusters
M            = 6;          % Max users per cluster (must satisfy S*M >= K)
gamma        = 0.2;        % FTPC decay factor
eta_ut       = 0.5;        % Proposed CSI-error clustering penalty weight
sigma_e2     = 0.05;       % Normalized CSI error variance
Gam          = 0.05;       % Minimum SIC SINR threshold (Step 3 SCA)
G            = 6;          % PSO swarm size
D            = 8;          % PSO iterations
theta_bounds = [0.01, 15]; % PSO search range for theta

% --- Monte Carlo & Map Display Toggles ---
num_mc             = 50;   % Monte Carlo drops (50 x 30 = 1,500 spatial samples)
base_seed          = 101;  % Reproducible Common Random Numbers seed
do_step3           = true;% false = fast Steps 1-2 (~1-3 min); true = add CVX SCA
snapshot_mc        = 0;    % 0 = auto-pick drop closest to mean; or 1..num_mc
show_se_labels     = true; % Print SE / Delta-R badges next to every user marker
draw_cluster_links = false;% true = draw thin dotted lines connecting paired users (Fig 1)
grid_res_m         = 4.0;  % Heatmap pixel spacing (m)
smooth_bw_m        = 24.0; % Gaussian smoothing bandwidth (m)
basemap_style      = 'satellite'; % 'satellite' (online) or 'none' (offline)
save_exports       = true; % Auto-save 300 DPI .png AND editable .fig files
osm_cache          = 'cairo_campus_osm_buildings.mat';
force_refetch_osm  = false;
results_file       = 'cairo_campus_final_results.mat';

%% ===================== 3. PRE-FLIGHT VALIDATION =========================
req_funcs = {'psoClustering', 'evalTheta', 'clusterUsers', 'beamform', ...
             'objAndGrad', 'armijoStep', 'lbfgsDirection', 'clusterRate', 'getOpt'};
if do_step3
    req_funcs{end+1} = 'powerAllocSCA';
end
missing = req_funcs(cellfun(@(f) exist(f, 'file') == 0, req_funcs));
if ~isempty(missing)
    error('Missing required functions on MATLAB path: %s\nRun cd() to your project folder first.', ...
          strjoin(missing, ', '));
end
if S * M < K
    error('Invalid clustering setup: S*M (%d) must be >= K (%d).', S*M, K);
end

%% ===================== 4. LOAD OR FETCH OSM BUILDINGS ===================
all_lats = [BS_lat; poly1(:,1); poly2(:,1)];
all_lons = [BS_lon; poly1(:,2); poly2(:,2)];
pad_deg  = 0.0005;
bbox     = [min(all_lats)-pad_deg, min(all_lons)-pad_deg, ...
            max(all_lats)+pad_deg, max(all_lons)+pad_deg];

buildings = loadOrFetchOSMBuildings(bbox, osm_cache, force_refetch_osm, toX, toY);
num_bldg  = numel(buildings);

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
    fprintf('[OSM] No building polygons available; using statistical 3GPP UMa fallback.\n');
end

%% ===================== 5. MONTE CARLO SIMULATION ========================
fprintf('\nRunning %d Monte Carlo drops (N=%d, K=%d, S=%d, M=%d, Ptot=%.0f dBm, h_BS=%.0f m)...\n', ...
        num_mc, N, K, S, M, Ptot_dBm, h_BS);

% Flat buffers for heatmap interpolation across all drops
all_x      = zeros(num_mc * K, 1);
all_y      = zeros(num_mc * K, 1);
all_in     = false(num_mc * K, 1);
all_los    = false(num_mc * K, 1);
all_p1     = false(num_mc * K, 1);
all_r_prop = zeros(num_mc * K, 1);
all_r_wang = zeros(num_mc * K, 1);
all_r_sca  = nan(num_mc * K, 1);

% Per-drop snapshot buffers
mat_x        = zeros(K, num_mc);
mat_y        = zeros(K, num_mc);
mat_in       = false(K, num_mc);
mat_los      = false(K, num_mc);
mat_hut      = zeros(K, num_mc);
mat_floor    = zeros(K, num_mc);
mat_o2i      = zeros(K, num_mc);
mat_r_prop   = zeros(K, num_mc);
mat_r_wang   = zeros(K, num_mc);
mat_r_sca    = nan(K, num_mc);
mat_cid_prop = zeros(K, num_mc);

sumrate_prop = zeros(num_mc, 1);
sumrate_wang = zeros(num_mc, 1);
sumrate_sca  = nan(num_mc, 1);
max_chk_err  = 0;

has_cvx = do_step3 && (exist('cvx_begin', 'file') > 0);
if do_step3 && ~has_cvx
    warning('do_step3=true requested, but CVX was not found on path. Skipping Step 3.');
end

xlim_samp = [min([p1_x; p2_x]), max([p1_x; p2_x])];
ylim_samp = [min([p1_y; p2_y]), max([p1_y; p2_y])];
t_start   = tic;

for mc = 1:num_mc
    rng(base_seed + mc, 'twister');

    % 5a. Sample K users uniformly over poly1 U poly2 (d_2D >= 10 m)
    [ux, uy, in_p1] = sampleCampusUsers(K, p1_x, p1_y, p2_x, p2_y, xlim_samp, ylim_samp);

    % 5b. Classify indoor/outdoor and LOS/NLOS using real OSM footprints
    [is_in, is_los] = classifyUsersWithBuildings(ux, uy, buildings, bs_bldg_idx);

    % 5c. Generate 3GPP UMa + O2I + ULA Rician/Rayleigh + Imperfect CSI channels
    [H_norm, kappa_sorted, perm, h_ut, floors, L_o2i] = generateCampusChannels( ...
        ux, uy, is_in, is_los, N, h_BS, fc_GHz, G_tx_dBi, sigma2_W, ...
        sigma_e2, O2I_mean_dB, O2I_std_dB, SF_LOS_dB, SF_NLOS_dB, ...
        max_floors, K_ric_out_dB, K_ric_in_dB);

    % Align user metadata with descending channel-gain order of H_norm
    ux     = ux(perm);
    uy     = uy(perm);
    in_p1  = in_p1(perm);
    is_in  = is_in(perm);
    is_los = is_los(perm);
    h_ut   = h_ut(perm);
    floors = floors(perm);
    L_o2i  = L_o2i(perm);

    % 5d. Proposed Error-Aware Clustering + Robust Beamforming (Steps 1-2)
    ut_prop = struct('eta', eta_ut, 'kappa', kappa_sorted);
    [~, se_prop_check, info_prop] = psoClustering( ...
        H_norm, S, M, gamma, Ptot_W, G, D, theta_bounds, base_seed + 1e6 + mc, ut_prop);

    r_prop = computeUserRatesFTPC(H_norm, info_prop.clusters, info_prop.Phi, ...
                                  gamma, Ptot_W, S, kappa_sorted);
    cid_prop = getClusterIds(info_prop.clusters, K);
    max_chk_err = max(max_chk_err, abs(sum(r_prop) - se_prop_check));

    % 5e. Baseline: Wang et al. (2022) — error-unaware design, true CSI-error eval
    ut_wang = struct('eta', 0, 'kappa', zeros(1, K));
    [~, ~, info_wang] = psoClustering( ...
        H_norm, S, M, gamma, Ptot_W, G, D, theta_bounds, base_seed + 1e6 + mc, ut_wang);

    r_wang = computeUserRatesFTPC(H_norm, info_wang.clusters, info_wang.Phi, ...
                                  gamma, Ptot_W, S, kappa_sorted);

    % 5f. Optional Step 3: Robust SCA Power Allocation (powerAllocSCA.m)
    r_sca = nan(K, 1);
    if has_cvx
        [r_sca, sr_sca] = runOptionalSCA(H_norm, info_prop.clusters, info_prop.Phi, ...
                                         kappa_sorted, Ptot_W, gamma, Gam);
        sumrate_sca(mc) = sr_sca;
    end

    % Store flat Monte Carlo buffers
    idx_rng = (mc - 1)*K + (1:K);
    all_x(idx_rng)      = ux;
    all_y(idx_rng)      = uy;
    all_in(idx_rng)     = is_in;
    all_los(idx_rng)    = is_los;
    all_p1(idx_rng)     = in_p1;
    all_r_prop(idx_rng) = r_prop;
    all_r_wang(idx_rng) = r_wang;
    all_r_sca(idx_rng)  = r_sca;

    % Store per-drop snapshot buffers
    mat_x(:, mc)        = ux;
    mat_y(:, mc)        = uy;
    mat_in(:, mc)       = is_in;
    mat_los(:, mc)      = is_los;
    mat_hut(:, mc)      = h_ut;
    mat_floor(:, mc)    = floors;
    mat_o2i(:, mc)      = L_o2i;
    mat_r_prop(:, mc)   = r_prop;
    mat_r_wang(:, mc)   = r_wang;
    mat_r_sca(:, mc)    = r_sca;
    mat_cid_prop(:, mc) = cid_prop;

    sumrate_prop(mc) = sum(r_prop);
    sumrate_wang(mc) = sum(r_wang);

    if mod(mc, 5) == 0 || mc == 1 || mc == num_mc
        elap  = toc(t_start);
        eta_s = elap * (num_mc - mc) / mc;
        fprintf('  Drop %2d/%2d | Prop = %6.2f | Wang = %6.2f bps/Hz | Elapsed: %5.1fs | ETA: %5.1fs\n', ...
                mc, num_mc, mean(sumrate_prop(1:mc)), mean(sumrate_wang(1:mc)), elap, eta_s);
    end
end

fprintf('\n[Verify] Max rate conservation error vs. clusterRate.m: %.2e bps/Hz\n', max_chk_err);

%% ===================== 6. BUILD SMOOTH CAMPUS FIELDS ====================
use_sca = has_cvx && (mean(~isnan(all_r_sca)) > 0.8);
if use_sca
    valid_drops   = ~isnan(sumrate_sca);
    primary_all   = all_r_sca;
    primary_label = 'Proposed Robust MIMO-NOMA (Steps 1-3 SCA)';
    mean_sr_prop  = mean(sumrate_sca(valid_drops));
    mean_sr_wang  = mean(sumrate_wang(valid_drops));
else
    primary_all   = all_r_prop;
    primary_label = 'Proposed Error-Aware MIMO-NOMA (Steps 1-2)';
    mean_sr_prop  = mean(sumrate_prop);
    mean_sr_wang  = mean(sumrate_wang);
end
gain_pct = 100 * (mean_sr_prop - mean_sr_wang) / max(mean_sr_wang, eps);

% Select representative snapshot drop to display on both maps
if snapshot_mc >= 1 && snapshot_mc <= num_mc
    snap_idx = round(snapshot_mc);
else
    if use_sca
        [~, snap_idx] = min(abs(sumrate_sca - mean_sr_prop));
    else
        [~, snap_idx] = min(abs(sumrate_prop - mean_sr_prop));
    end
end

snap = struct();
snap.mc_idx   = snap_idx;
snap.ux       = mat_x(:, snap_idx);
snap.uy       = mat_y(:, snap_idx);
snap.lat      = toLat(snap.uy);
snap.lon      = toLon(snap.ux);
snap.d2d      = hypot(snap.ux, snap.uy);
snap.is_in    = mat_in(:, snap_idx);
snap.is_los   = mat_los(:, snap_idx);
snap.h_ut     = mat_hut(:, snap_idx);
snap.floor    = mat_floor(:, snap_idx);
snap.L_o2i    = mat_o2i(:, snap_idx);
snap.cid_prop = mat_cid_prop(:, snap_idx);
snap.r_wang   = mat_r_wang(:, snap_idx);
if use_sca && all(~isnan(mat_r_sca(:, snap_idx)))
    snap.r_prop = mat_r_sca(:, snap_idx);
else
    snap.r_prop = mat_r_prop(:, snap_idx);
end
snap.sr_prop = sum(snap.r_prop);
snap.sr_wang = sum(snap.r_wang);
snap.dr      = snap.r_prop - snap.r_wang;

% Construct fine campus evaluation grid clipped to poly1 U poly2
gx_vec = xlim_samp(1):grid_res_m:xlim_samp(2);
gy_vec = ylim_samp(1):grid_res_m:ylim_samp(2);
[GX, GY] = meshgrid(gx_vec, gy_vec);
in_campus = inpolygon(GX, GY, p1_x, p1_y) | inpolygon(GX, GY, p2_x, p2_y);
g_x = GX(in_campus);
g_y = GY(in_campus);

% Indoor/outdoor pixel classification preserves crisp building attenuation edges
g_in = false(size(g_x));
for b = 1:num_bldg
    cand = (g_x >= buildings(b).xmin) & (g_x <= buildings(b).xmax) & ...
           (g_y >= buildings(b).ymin) & (g_y <= buildings(b).ymax);
    if any(cand)
        g_in(cand) = g_in(cand) | inpolygon(g_x(cand), g_y(cand), buildings(b).x, buildings(b).y);
    end
end

valid_p = ~isnan(primary_all);
Z_prop  = smoothCampusField(g_x, g_y, g_in, all_x(valid_p), all_y(valid_p), ...
                            all_in(valid_p), primary_all(valid_p), smooth_bw_m, num_bldg > 0);
Z_wang  = smoothCampusField(g_x, g_y, g_in, all_x(valid_p), all_y(valid_p), ...
                            all_in(valid_p), all_r_wang(valid_p), smooth_bw_m, num_bldg > 0);
Z_diff  = Z_prop - Z_wang;

g_lat = toLat(g_y);
g_lon = toLon(g_x);

[bldg_lat_vec, bldg_lon_vec] = packBuildingOutlines(buildings);

%% ===================== 7. SAVE RESULTS BEFORE PLOTTING ==================
save(results_file, 'g_lat', 'g_lon', 'g_in', 'Z_prop', 'Z_wang', 'Z_diff', ...
     'sumrate_prop', 'sumrate_wang', 'sumrate_sca', 'all_x', 'all_y', ...
     'all_in', 'all_los', 'all_p1', 'all_r_prop', 'all_r_wang', 'all_r_sca', 'snap', ...
     'buildings', 'poly1', 'poly2', 'BS_lat', 'BS_lon', ...
     'h_BS', 'Ptot_dBm', 'fc_GHz', 'B_Hz', 'sigma_e2', 'N', 'K', 'S', 'M', ...
     'num_mc', 'use_sca', 'primary_label', 'mean_sr_prop', 'mean_sr_wang', 'gain_pct');
fprintf('Saved full results and snapshot users to %s\n', results_file);

%% ===================== 8. SUMMARY & PER-USER TABLE ======================
fprintf('\n================ CAIRO UNIVERSITY CAMPUS SUMMARY ================\n');
fprintf('  Monte Carlo Drops        : %d (%d total user realizations)\n', num_mc, num_mc * K);
fprintf('  BS Config                : h_BS=%.0f m, Ptot=%.0f dBm, fc=%.1f GHz, B=%.0f MHz, N=%d\n', ...
        h_BS, Ptot_dBm, fc_GHz, B_Hz/1e6, N);
fprintf('  Indoor Fraction (OSM)    : %.1f%% | LOS Fraction: %.1f%%\n', ...
        100*mean(all_in), 100*mean(all_los));
fprintf('  Avg Sum Rate (Proposed)  : %.3f bps/Hz (%.1f Mbps over %.0f MHz)\n', ...
        mean_sr_prop, mean_sr_prop * B_Hz / 1e6, B_Hz / 1e6);
fprintf('  Avg Sum Rate (Wang 2022) : %.3f bps/Hz (%.1f Mbps over %.0f MHz)\n', ...
        mean_sr_wang, mean_sr_wang * B_Hz / 1e6, B_Hz / 1e6);
fprintf('  Net Avg Sum-Rate Gain    : %+.3f bps/Hz (%+.2f%%)\n', ...
        mean_sr_prop - mean_sr_wang, gain_pct);
if any(valid_p & ~all_in) && any(valid_p & all_in)
    fprintf('  Mean User SE (Outdoor)   : %.3f bps/Hz (Prop) vs %.3f bps/Hz (Wang)\n', ...
            mean(primary_all(valid_p & ~all_in)), mean(all_r_wang(valid_p & ~all_in)));
    fprintf('  Mean User SE (Indoor)    : %.3f bps/Hz (Prop) vs %.3f bps/Hz (Wang)\n', ...
            mean(primary_all(valid_p &  all_in)), mean(all_r_wang(valid_p &  all_in)));
end
if any(valid_p & all_p1) && any(valid_p & ~all_p1)
    fprintf('  Mean User SE (East Poly1): %.3f bps/Hz | (West Poly2): %.3f bps/Hz\n', ...
            mean(primary_all(valid_p & all_p1)), mean(primary_all(valid_p & ~all_p1)));
end
if has_cvx && any(~isnan(sumrate_sca))
    fprintf('  SCA Feasibility          : %d/%d drops\n', sum(~isnan(sumrate_sca)), num_mc);
end

fprintf('\n--- Representative Snapshot Drop #%d (Prop Sum=%.2f | Wang Sum=%.2f | %d Indoor, %d Outdoor) ---\n', ...
        snap.mc_idx, snap.sr_prop, snap.sr_wang, sum(snap.is_in), sum(~snap.is_in));
fprintf('  User |  Env    | Link | d2D(m) | h_UT | O2I(dB) | Clust | SE_prop | SE_wang |  DeltaR\n');
fprintf('  -----+---------+------+--------+------+---------+-------+---------+---------+--------\n');
for k = 1:K
    if snap.is_in(k),  env_s = 'Indoor '; else, env_s = 'Outdoor'; end
    if snap.is_los(k), los_s = 'LOS ';    else, los_s = 'NLOS';    end
    fprintf('   U%02d | %s | %s |  %5.1f | %4.1f |   %5.1f |  %2d   |  %5.3f  |  %5.3f  | %+6.3f\n', ...
            k, env_s, los_s, snap.d2d(k), snap.h_ut(k), snap.L_o2i(k), ...
            snap.cid_prop(k), snap.r_prop(k), snap.r_wang(k), snap.dr(k));
end
fprintf('=================================================================\n');

%% ===================== 9. PLOT ONLY TWO MAPS ============================
lat_lim = [min(all_lats) - 0.00032, max(all_lats) + 0.00032];
lon_lim = [min(all_lons) - 0.00042, max(all_lons) + 0.00042];

c_lo = min(Z_prop);
c_hi = max(Z_prop);
if c_hi <= c_lo, c_hi = c_lo + 0.1; end

dmax = max(abs(Z_diff));
if dmax < 1e-4, dmax = 0.05; end

clust_colors = getDistinctClusterColors(S);
cmap_div     = divergingBlueWhiteRed(256);

% Precompute shared non-overlapping badge offsets once for both maps
[lx_lbl, ly_lbl] = spreadLabelPositions(snap.ux, snap.uy, 26.0, 14.5);

% --- FIGURE 1: Proposed SE Map Only + Indoor/Outdoor Users & SE Badges ---
fig1 = figure('Name', 'Fig 1: Proposed SE Map (Cairo Univ. Campus)', ...
              'Color', 'w', 'Position', [50, 50, 1020, 790]);
gx1 = geoaxes(fig1);
is_dark1 = plotCampusLayer(gx1, g_lat, g_lon, Z_prop, 28, turbo(256), [c_lo, c_hi], ...
                           bldg_lat_vec, bldg_lon_vec, poly1, poly2, BS_lat, BS_lon, ...
                           lat_lim, lon_lim, basemap_style);

u_rgb_prop = zeros(K, 3);
for k = 1:K
    c_id = snap.cid_prop(k);
    if c_id >= 1
        u_rgb_prop(k, :) = clust_colors(mod(c_id - 1, size(clust_colors, 1)) + 1, :);
    else
        u_rgb_prop(k, :) = [0.5 0.5 0.5];
    end
end

plotUsersOverlay(gx1, snap, u_rgb_prop, snap.r_prop, '%.2f', lx_lbl, ly_lbl, ...
                 toLat, toLon, show_se_labels, draw_cluster_links, clust_colors, ...
                 115, 6.8, is_dark1, BS_lat, BS_lon, h_BS, ...
                 'Outdoor User (color = cluster)', 'Indoor User (15 dB O2I)');

cb1 = colorbar(gx1);
cb1.Label.String   = 'Expected User Spectral Efficiency (bps/Hz)';
cb1.Label.FontSize = 11;

title(gx1, sprintf('Proposed SE Heatmap & NOMA Clusters — %s\nUMa h_{BS}=%.0fm, %.1f GHz, %.0f dBm, \\sigma_e^2=%.2f | Drop #%d (%d In / %d Out) | Avg Sum=%.2f bps/Hz', ...
      primary_label, h_BS, fc_GHz, Ptot_dBm, sigma_e2, snap.mc_idx, ...
      sum(snap.is_in), sum(~snap.is_in), mean_sr_prop), 'FontSize', 10.5);

% --- FIGURE 2: Spatial Gain Map (Delta R) Only + Indoor/Outdoor Users ---
fig2 = figure('Name', 'Fig 2: Spatial Gain Map Delta R (Proposed - Wang)', ...
              'Color', 'w', 'Position', [110, 80, 1020, 790]);
gx2 = geoaxes(fig2);
is_dark2 = plotCampusLayer(gx2, g_lat, g_lon, Z_diff, 28, cmap_div, [-dmax, dmax], ...
                           bldg_lat_vec, bldg_lon_vec, poly1, poly2, BS_lat, BS_lon, ...
                           lat_lim, lon_lim, basemap_style);

% Map user marker fills onto the exact same [-dmax, dmax] colorbar scale
u_rgb_gain = mapValuesToColormap(snap.dr, [-dmax, dmax], cmap_div);

plotUsersOverlay(gx2, snap, u_rgb_gain, snap.dr, '%+.2f', lx_lbl, ly_lbl, ...
                 toLat, toLon, show_se_labels, false, clust_colors, ...
                 115, 6.8, is_dark2, BS_lat, BS_lon, h_BS, ...
                 'Outdoor User (color = \DeltaR)', 'Indoor User (15 dB O2I)');

cb2 = colorbar(gx2);
cb2.Label.String   = '\DeltaR = R_{Proposed} - R_{Wang} (bps/Hz)';
cb2.Label.FontSize = 11;

title(gx2, sprintf('Spatial Gain Map: \\DeltaR = R_{Proposed} - R_{Wang} (Wang et al. 2022)\nAvg Sum-Rate Gain = %+.2f bps/Hz (%+.2f%%) | Drop #%d (%d In / %d Out)', ...
      mean_sr_prop - mean_sr_wang, gain_pct, snap.mc_idx, ...
      sum(snap.is_in), sum(~snap.is_in)), 'FontSize', 10.5);

%% ===================== 10. SAFE AUTO-EXPORT (.PNG & .FIG) ===============
drawnow;
if save_exports
    if is_dark1 || is_dark2
        fprintf('Waiting 3 s for satellite tiles to finish rendering before saving...\n');
        pause(3);
    end
    safeSaveFigure(fig1, 'cairo_final_fig1_proposed_se');
    safeSaveFigure(fig2, 'cairo_final_fig2_delta_r');
end


%% ========================================================================
%  LOCAL HELPER FUNCTIONS (Base MATLAB Only)
% ========================================================================

function safeSaveFigure(figHandle, baseName)
    try
        exportgraphics(figHandle, [baseName '.png'], 'Resolution', 300);
        fprintf('Saved %s.png (300 DPI)\n', baseName);
    catch ME
        warning('PNG export failed for %s (%s).', baseName, ME.message);
    end
    try
        savefig(figHandle, [baseName '.fig']);
        fprintf('Saved %s.fig (editable MATLAB figure)\n', baseName);
    catch ME
        warning('FIG export failed for %s (%s).', baseName, ME.message);
    end
end

function is_dark = plotCampusLayer(gx, g_lat, g_lon, Z, pt_sz, cmap, clims, ...
                                   bldg_lat, bldg_lon, poly1, poly2, BS_lat, BS_lon, ...
                                   lat_lim, lon_lim, bmap_style)
    try
        geobasemap(gx, bmap_style);
        active_bmap = bmap_style;
    catch
        geobasemap(gx, 'none');
        active_bmap = 'none';
    end
    is_dark = any(strcmp(active_bmap, {'satellite', 'darkwater', 'streets-dark'}));
    if is_dark
        bldg_col = [0.90 0.90 0.90];
        poly_col = [1.00 1.00 1.00];
        edge_col = [1.00 1.00 1.00];
    else
        bldg_col = [0.25 0.25 0.30];
        poly_col = [0.05 0.08 0.18];
        edge_col = [0.10 0.10 0.10];
    end

    hold(gx, 'on');
    geoscatter(gx, g_lat, g_lon, pt_sz, Z, 's', 'filled', ...
               'MarkerFaceAlpha', 0.72, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');

    if ~isempty(bldg_lat)
        geoplot(gx, bldg_lat, bldg_lon, '-', 'Color', bldg_col, ...
                'LineWidth', 0.55, 'HandleVisibility', 'off');
    end

    geoplot(gx, [poly1(:,1); poly1(1,1)], [poly1(:,2); poly1(1,2)], '-', ...
            'Color', poly_col, 'LineWidth', 1.8, 'HandleVisibility', 'off');
    geoplot(gx, [poly2(:,1); poly2(1,1)], [poly2(:,2); poly2(1,2)], '-', ...
            'Color', poly_col, 'LineWidth', 1.8, 'HandleVisibility', 'off');

    geoscatter(gx, BS_lat, BS_lon, 175, [0.05 0.05 0.05], '^', 'filled', ...
               'MarkerEdgeColor', edge_col, 'LineWidth', 1.5, 'HandleVisibility', 'off');

    colormap(gx, cmap);
    clim(gx, clims);
    geolimits(gx, lat_lim, lon_lim);
end

function plotUsersOverlay(gx, snap, u_rgb, badge_vals, badge_fmt, lx, ly, ...
                          toLat, toLon, show_labels, draw_links, clust_colors, ...
                          mk_sz, font_sz, is_dark, BS_lat, BS_lon, h_BS, ...
                          out_leg_txt, in_leg_txt)

    K = numel(snap.lat);
    if is_dark
        edge_col = [1.00 1.00 1.00];
        poly_col = [1.00 1.00 1.00];
    else
        edge_col = [0.10 0.10 0.10];
        poly_col = [0.05 0.08 0.18];
    end

    % Optional dotted lines linking paired users in the same cluster
    if draw_links
        uniq_c = unique(snap.cid_prop);
        for ii = 1:numel(uniq_c)
            c_id = uniq_c(ii);
            if c_id < 1, continue; end
            mem = find(snap.cid_prop == c_id);
            if numel(mem) >= 2
                col = clust_colors(mod(c_id - 1, size(clust_colors, 1)) + 1, :);
                geoplot(gx, snap.lat(mem), snap.lon(mem), ':', ...
                        'Color', col, 'LineWidth', 1.25, 'HandleVisibility', 'off');
            end
        end
    end

    out_idx = find(~snap.is_in);
    in_idx  = find(snap.is_in);

    % Outdoor users: circles
    if ~isempty(out_idx)
        hs_out = geoscatter(gx, snap.lat(out_idx), snap.lon(out_idx), mk_sz, ...
                            u_rgb(out_idx, :), 'o', 'filled', ...
                            'MarkerEdgeColor', edge_col, 'LineWidth', 1.35, ...
                            'HandleVisibility', 'off');
        addUserDataTips(hs_out, out_idx, snap.cid_prop(out_idx), snap.is_in(out_idx), ...
                        snap.is_los(out_idx), snap.h_ut(out_idx), ...
                        snap.r_prop(out_idx), snap.r_wang(out_idx));
    end

    % Indoor users: diamonds
    if ~isempty(in_idx)
        hs_in = geoscatter(gx, snap.lat(in_idx), snap.lon(in_idx), mk_sz, ...
                           u_rgb(in_idx, :), 'd', 'filled', ...
                           'MarkerEdgeColor', edge_col, 'LineWidth', 1.35, ...
                           'HandleVisibility', 'off');
        addUserDataTips(hs_in, in_idx, snap.cid_prop(in_idx), snap.is_in(in_idx), ...
                        snap.is_los(in_idx), snap.h_ut(in_idx), ...
                        snap.r_prop(in_idx), snap.r_wang(in_idx));
    end

    % Re-plot BS triangle on top so no user marker ever covers it
    geoscatter(gx, BS_lat, BS_lon, 175, [0.05 0.05 0.05], '^', 'filled', ...
               'MarkerEdgeColor', edge_col, 'LineWidth', 1.5, 'HandleVisibility', 'off');

    % Non-overlapping numeric badges next to every user marker
    if show_labels
        for k = 1:K
            dist_shift = hypot(lx(k) - snap.ux(k), ly(k) - snap.uy(k));
            if dist_shift > 17.0
                geoplot(gx, [snap.lat(k), toLat(ly(k))], [snap.lon(k), toLon(lx(k))], '-', ...
                        'Color', edge_col, 'LineWidth', 0.55, 'HandleVisibility', 'off');
            end
            text(toLat(ly(k)), toLon(lx(k)), sprintf(badge_fmt, badge_vals(k)), ...
                 'Parent', gx, 'FontSize', font_sz, 'FontWeight', 'bold', ...
                 'Color', [1 1 1], 'BackgroundColor', [0.05 0.05 0.05], ...
                 'Margin', 1, 'HorizontalAlignment', 'center', ...
                 'VerticalAlignment', 'middle', 'Clipping', 'on');
        end
    end

    % Clean legend handles
    h_bs   = geoscatter(gx, NaN, NaN, 120, [0.05 0.05 0.05], '^', 'filled', ...
                        'MarkerEdgeColor', edge_col, 'LineWidth', 1.2, ...
                        'DisplayName', sprintf('BS (h = %.0f m)', h_BS));
    h_out  = geoscatter(gx, NaN, NaN, 90, [0.75 0.75 0.75], 'o', 'filled', ...
                        'MarkerEdgeColor', edge_col, 'LineWidth', 1.2, ...
                        'DisplayName', out_leg_txt);
    h_in   = geoscatter(gx, NaN, NaN, 90, [0.75 0.75 0.75], 'd', 'filled', ...
                        'MarkerEdgeColor', edge_col, 'LineWidth', 1.2, ...
                        'DisplayName', in_leg_txt);
    h_poly = geoplot(gx, NaN, NaN, '-', 'Color', poly_col, 'LineWidth', 1.8, ...
                     'DisplayName', 'Campus Area');

    leg_h = [h_bs, h_out, h_in, h_poly];
    leg_h = leg_h(isgraphics(leg_h));
    lg = legend(gx, leg_h, 'Location', 'southeast', 'FontSize', 9);
    if is_dark
        lg.Color     = [0.12 0.12 0.12];
        lg.TextColor = [1 1 1];
        lg.EdgeColor = [1 1 1];
    end
end

function addUserDataTips(h_sc, uids, cids, is_in_sub, is_los_sub, h_ut_sub, r_p, r_w)
    if isempty(uids) || ~isgraphics(h_sc), return; end
    env_str = repmat("Outdoor", numel(uids), 1);
    env_str(is_in_sub) = "Indoor";
    los_str = repmat("LOS", numel(uids), 1);
    los_str(~is_los_sub) = "NLOS";
    dtt = h_sc.DataTipTemplate;
    dtt.DataTipRows(end+1) = dataTipTextRow('User #', uids, '%d');
    dtt.DataTipRows(end+1) = dataTipTextRow('Cluster', cids, '%d');
    dtt.DataTipRows(end+1) = dataTipTextRow('Env', env_str);
    dtt.DataTipRows(end+1) = dataTipTextRow('Link', los_str);
    dtt.DataTipRows(end+1) = dataTipTextRow('h_UT (m)', h_ut_sub, '%.1f');
    dtt.DataTipRows(end+1) = dataTipTextRow('Proposed SE (bps/Hz)', r_p, '%.3f');
    dtt.DataTipRows(end+1) = dataTipTextRow('Wang SE (bps/Hz)', r_w, '%.3f');
    dtt.DataTipRows(end+1) = dataTipTextRow('Gain dR (bps/Hz)', r_p - r_w, '%+.3f');
end

function [lx, ly] = spreadLabelPositions(ux, uy, min_dx, min_dy)
    K  = numel(ux);
    ax = ux(:);
    ay = uy(:) + 11.5;
    lx = ax;
    ly = ay;

    for iter = 1:35
        fx = zeros(K, 1);
        fy = zeros(K, 1);
        for i = 1:K
            for j = i+1:K
                dx = lx(i) - lx(j);
                dy = ly(i) - ly(j);
                if abs(dx) < min_dx && abs(dy) < min_dy
                    ox = min_dx - abs(dx);
                    oy = min_dy - abs(dy);
                    if oy <= ox
                        sgn = sign(dy); if sgn == 0, sgn = 1; end
                        push = 0.55 * oy * sgn;
                        fy(i) = fy(i) + push;
                        fy(j) = fy(j) - push;
                    else
                        sgn = sign(dx); if sgn == 0, sgn = 1; end
                        push = 0.55 * ox * sgn;
                        fx(i) = fx(i) + push;
                        fx(j) = fx(j) - push;
                    end
                end
            end
        end
        lx = lx + fx + 0.08 * (ax - lx);
        ly = ly + fy + 0.08 * (ay - ly);
    end
end

function cid = getClusterIds(clusters, K)
    cid = zeros(K, 1);
    for n = 1:numel(clusters)
        idx = clusters{n};
        cid(idx) = n;
    end
end

function cmap = getDistinctClusterColors(S)
    base = [ ...
        0.95 0.15 0.15;  % red
        0.10 0.85 0.25;  % bright green
        0.10 0.35 0.98;  % royal blue
        1.00 0.60 0.05;  % orange
        0.92 0.10 0.72;  % magenta
        0.00 0.85 0.92;  % cyan
        0.98 0.88 0.10;  % yellow
        0.55 0.15 0.95;  % violet
        0.60 0.95 0.15;  % lime
        0.00 0.55 0.55;  % teal
        1.00 0.40 0.55;  % coral pink
        0.38 0.70 1.00;  % sky blue
        0.85 0.55 0.15;  % amber
        0.72 0.25 0.55;  % plum
        0.20 0.60 0.25;  % emerald
        0.95 0.70 0.75]; % soft rose
    if S <= size(base, 1)
        cmap = base(1:S, :);
    else
        cmap = [base; hsv(S - size(base, 1))];
    end
end

function rgb = mapValuesToColormap(vals, clims, cmap)
    n_c = size(cmap, 1);
    t   = (vals - clims(1)) / max(clims(2) - clims(1), eps);
    t   = min(max(t, 0), 1);
    idx = 1 + round(t * (n_c - 1));
    rgb = cmap(idx, :);
end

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
    cnt   = 0;
    for i = 1:numel(elems)
        el = getItem(elems, i);
        if ~isstruct(el) || ~isfield(el, 'type'), continue; end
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
    if iscell(container), item = container{idx}; else, item = container(idx); end
end

function [lats, lons] = extractGeomLatLon(geom)
    lats = []; lons = [];
    if isempty(geom), return; end
    if isstruct(geom) && isfield(geom, 'lat') && isfield(geom, 'lon')
        lats = [geom.lat].'; lons = [geom.lon].';
    elseif iscell(geom)
        ng = numel(geom); lats = nan(ng, 1); lons = nan(ng, 1);
        for k = 1:ng
            pt = geom{k};
            if isstruct(pt) && isfield(pt, 'lat') && isfield(pt, 'lon')
                lats(k) = pt.lat; lons(k) = pt.lon;
            end
        end
        ok = ~isnan(lats) & ~isnan(lons);
        lats = lats(ok); lons = lons(ok);
    end
end

function [buildings, cnt] = appendBuilding(buildings, cnt, lats, lons, toX, toY)
    if numel(lats) < 3, return; end
    if lats(1) ~= lats(end) || lons(1) ~= lons(end)
        lats(end+1) = lats(1); lons(end+1) = lons(1);
    end
    bx = toX(lons); by = toY(lats);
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
    ux = zeros(K, 1); uy = zeros(K, 1); in_p1 = false(K, 1); got = 0;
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
    K = numel(ux); num_b = numel(buildings);
    is_in = false(K, 1); is_los = true(K, 1);

    if num_b == 0
        d2d = hypot(ux, uy);
        p_los = min(18 ./ d2d, 1) .* (1 - exp(-d2d / 63)) + exp(-d2d / 63);
        is_los = rand(K, 1) < p_los;
        is_in  = rand(K, 1) < 0.65;
        return;
    end

    for k = 1:K
        xk = ux(k); yk = uy(k); in_bldg = 0;
        for b = 1:num_b
            if xk >= buildings(b).xmin && xk <= buildings(b).xmax && ...
               yk >= buildings(b).ymin && yk <= buildings(b).ymax
                if inpolygon(xk, yk, buildings(b).x, buildings(b).y)
                    is_in(k) = true; in_bldg = b; break;
                end
            end
        end
        r_xmin = min(0, xk); r_xmax = max(0, xk);
        r_ymin = min(0, yk); r_ymax = max(0, yk);
        for b = 1:num_b
            if b == in_bldg || b == bs_bldg_idx, continue; end
            if buildings(b).xmax < r_xmin || buildings(b).xmin > r_xmax || ...
               buildings(b).ymax < r_ymin || buildings(b).ymin > r_ymax
                continue;
            end
            if rayIntersectsPolygon(xk, yk, buildings(b).x, buildings(b).y)
                is_los(k) = false; break;
            end
        end
    end
end

function hit = rayIntersectsPolygon(rx, ry, px, py)
    x1 = px(1:end-1); y1 = py(1:end-1);
    sx = px(2:end) - x1; sy = py(2:end) - y1;
    rxs = rx * sy - ry * sx;
    valid = abs(rxs) > 1e-12;
    if ~any(valid), hit = false; return; end
    t = (x1(valid) .* sy(valid) - y1(valid) .* sx(valid)) ./ rxs(valid);
    u = (x1(valid) .* ry        - y1(valid) .* rx       ) ./ rxs(valid);
    hit = any(t > 1e-3 & t < (1 - 1e-3) & u >= 0 & u <= 1);
end

function [H_norm, kappa_sorted, order, h_ut, floors, L_o2i] = generateCampusChannels( ...
        ux, uy, is_in, is_los, N, h_BS, fc_GHz, G_tx_dBi, sigma2_W, ...
        sigma_e2, O2I_mean_dB, O2I_std_dB, SF_LOS_dB, SF_NLOS_dB, ...
        max_floors, K_ric_out_dB, K_ric_in_dB)

    K = numel(ux);
    ghat   = zeros(N, K);
    beta   = zeros(1, K);
    h_ut   = zeros(K, 1);
    floors = ones(K, 1);
    L_o2i  = zeros(K, 1);

    K_out   = 10^(K_ric_out_dB / 10);
    K_in    = 10^(K_ric_in_dB  / 10);
    ant_idx = (0:N-1).';

    for k = 1:K
        d_2D = max(hypot(ux(k), uy(k)), 10.0);
        if is_in(k)
            fl = randi([1, max_floors]);
            floors(k) = fl;
            h_ut(k)   = 1.5 + 3.0 * (fl - 1);
            L_o2i(k)  = max(0.0, O2I_mean_dB + O2I_std_dB * randn());
        else
            floors(k) = 0;
            h_ut(k)   = 1.5;
            L_o2i(k)  = 0.0;
        end

        d_3D = hypot(d_2D, h_BS - h_ut(k));
        PL_LOS = 28.0 + 22.0*log10(d_3D) + 20.0*log10(fc_GHz);
        if is_los(k)
            PL_dB = PL_LOS;
            chi   = SF_LOS_dB * randn();
        else
            PL_NLOS_raw = 13.54 + 39.08*log10(d_3D) + 20.0*log10(fc_GHz) - 0.6*(h_ut(k) - 1.5);
            PL_dB = max(PL_LOS, PL_NLOS_raw);
            chi   = SF_NLOS_dB * randn();
        end

        beta(k) = 10^((G_tx_dBi - PL_dB - L_o2i(k) + chi) / 10);

        g_ray = (randn(N, 1) + 1j*randn(N, 1)) / sqrt(2);
        if is_los(k)
            sin_az = ux(k) / d_2D;
            a_ula  = exp(1j * pi * ant_idx * sin_az);
            Kr = K_out; if is_in(k), Kr = K_in; end
            g_unit = sqrt(Kr / (Kr + 1)) * exp(1j*2*pi*rand()) * a_ula + ...
                     sqrt(1  / (Kr + 1)) * g_ray;
        else
            g_unit = g_ray;
        end
        ghat(:, k) = sqrt(1 - sigma_e2) * g_unit;
    end

    H_norm = (ghat .* sqrt(beta)) / sqrt(sigma2_W);
    kappa  = (sigma_e2 / sigma2_W) * beta;

    [~, order]   = sort(sum(abs(H_norm).^2, 1), 'descend');
    order        = order(:);
    H_norm       = H_norm(:, order);
    kappa_sorted = kappa(order);
end

function u_rates = computeUserRatesFTPC(H_norm, clusters, PhiAll, gamma, Ptot, S, kappa_sorted)
    [N, K]  = size(H_norm);
    Pc      = Ptot / S;
    u_rates = zeros(K, 1);
    for n = 1:numel(clusters)
        idx = clusters{n}; m = numel(idx);
        if m == 0, continue; end
        Hc  = H_norm(:, idx);
        w   = exp(1j * PhiAll{n}(:)) / sqrt(N);
        g   = abs(Hc' * w).^2;
        kap = kappa_sorted(idx).';
        p   = Pc * g.^(-gamma) / sum(g.^(-gamma));
        for l = 1:m
            interf = 0;
            for b = [1:l-1, l+1:m]
                if g(b) > g(l)
                    interf = interf + p(b) * g(l);
                end
            end
            I_err = kap(l) * Pc * S;
            u_rates(idx(l)) = log2(1 + p(l) * g(l) / (1 + interf + I_err));
        end
    end
end

function [u_rates, total_rate] = runOptionalSCA(H_norm, clusters, PhiAll, kappa_sorted, Ptot, gamma, Gam)
    [N, K] = size(H_norm); S = numel(clusters);
    u_rates = nan(K, 1); total_rate = nan;
    gc = cell(1, S); kc = cell(1, S); ords = cell(1, S);
    for n = 1:S
        idx = clusters{n}; Hc = H_norm(:, idx);
        w = exp(1j * PhiAll{n}(:)) / sqrt(N);
        gn = abs(Hc' * w).^2; kk = kappa_sorted(idx).';
        [gc{n}, ords{n}] = sort(gn, 'descend');
        kc{n} = kk(ords{n});
    end
    try
        [pc, total_rate] = powerAllocSCA(gc, kc, Ptot, gamma, Gam);
        P_used = sum(cellfun(@sum, pc));
        u_rates = zeros(K, 1);
        for n = 1:S
            idx = clusters{n}; ord = ords{n}; gn = gc{n}; kk = kc{n}; pn = pc{n};
            for l = 1:numel(gn)
                psi = 1 + kk(l) * P_used;
                if l > 1, psi = psi + gn(l) * sum(pn(1:l-1)); end
                u_rates(idx(ord(l))) = log2(1 + pn(l) * gn(l) / psi);
            end
        end
    catch
        % Leave NaN if Gamma is infeasible on this drop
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
    ng = numel(gx); z = zeros(ng, 1); inv2s = 1 / (2 * bw^2);
    chunk = 500; sx_r = sx(:).'; sy_r = sy(:).'; sv_c = sv(:);
    for i1 = 1:chunk:ng
        i2 = min(i1 + chunk - 1, ng);
        d2 = (gx(i1:i2) - sx_r).^2 + (gy(i1:i2) - sy_r).^2;
        W  = exp(-(d2 - min(d2, [], 2)) * inv2s);
        z(i1:i2) = (W * sv_c) ./ sum(W, 2);
    end
end

function [lat_vec, lon_vec] = packBuildingOutlines(buildings)
    if isempty(buildings), lat_vec = []; lon_vec = []; return; end
    total_pts = sum(arrayfun(@(b) numel(b.lat) + 1, buildings));
    lat_vec = nan(total_pts, 1); lon_vec = nan(total_pts, 1); pos = 1;
    for b = 1:numel(buildings)
        n = numel(buildings(b).lat);
        lat_vec(pos:pos+n-1) = buildings(b).lat;
        lon_vec(pos:pos+n-1) = buildings(b).lon;
        pos = pos + n + 1;
    end
end

function cmap = divergingBlueWhiteRed(n)
    half = floor(n / 2);
    t1 = linspace(0, 1, half).'; t2 = linspace(0, 1, n - half).';
    cmap = [0.15 + 0.85*t1, 0.35 + 0.65*t1, 0.85 + 0.15*t1; ...
            1.00 - 0.15*t2, 1.00 - 0.85*t2, 1.00 - 0.85*t2];
end