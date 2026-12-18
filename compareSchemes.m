function res = compareSchemes(P, snr_db, sigma_e2, num_mc, scaIters, sca_eta)
% COMPARESCHEMES  Wang et al. (2022) vs. proposed robust framework vs. static FTPC,
% on the same random drops, with every rate evaluated under the TRUE CSI error.
%
%   'wang'     : design (clustering, beamforming, SCA power) IGNORES the CSI error
%                (eta = 0, kappa = 0), then judged with the real error
%   'proposed' : error-aware utility (eta_pen), robust beamforming, robust SCA (kappa terms)
%   'ftpc'     : Wang's clustering + beamforming with static FTPC power (no Step 3)
%
%   P        : figParams() struct       snr_db : P_tot/sigma^2 in dB (sigma^2 = 1)
%   sigma_e2 : CSI error variance        num_mc : Monte Carlo drops
%   scaIters : max SCA iterations (default 14)   sca_eta : SCA tolerance (0 = run all)
    if nargin < 5 || isempty(scaIters), scaIters = 14;   end
    if nargin < 6 || isempty(sca_eta),  sca_eta  = 1e-3; end

    Ptot = 10^(snr_db / 10);                 % sigma^2 = 1
    N = P.N; K = P.K; S = P.S; M = P.M; gamma = P.gamma; G = P.G; D = P.D;
    eta_ut = P.eta_ut; base_seed = P.base_seed;
    Pc = Ptot / S;

    Hs = cell(num_mc, 1);  Ks = cell(num_mc, 1);  D0 = cell(num_mc, 1);  D1 = cell(num_mc, 1);
    R_ftpc = zeros(num_mc, 1);  R_pf = zeros(num_mc, 1);

    % ---- designs (clustering + beamforming): parallel-safe ----
    parfor mc = 1:num_mc
        rng(base_seed + mc);
        gp = struct('alpha', P.alpha, 'sigma_sh_db', P.sh_db, 'sigma_e2', sigma_e2, ...
                    'sigma2', 1, 'd_range', P.d_range, ...
                    'd_mode', getOpt(P, 'd_mode', 'uniform'), ...
                    'r2_range', getOpt(P, 'r_range', [80^2, 240^2]), 'd_ref', getOpt(P, 'd_ref', 200));
        [H, kap] = generateChannels(N, K, gp);
        seed = base_seed + 1e6 + mc;

        ut0 = struct('eta', 0, 'kappa', zeros(1, K));          % Wang: ignores the error
        [~, ~, i0] = psoClustering(H, S, M, gamma, Ptot, G, D, [0 1], seed, ut0);
        ut1 = struct('eta', eta_ut, 'kappa', kap);             % proposed: error-aware
        [~, se1, i1] = psoClustering(H, S, M, gamma, Ptot, G, D, [0 1], seed, ut1);

        r0 = 0;                                                % Wang design, FTPC power, TRUE error
        for n = 1:numel(i0.clusters)
            idx = i0.clusters{n};
            r0 = r0 + clusterRate(H(:, idx), i0.Phi{n}, gamma, Pc, S, kap(idx).');
        end
        R_ftpc(mc) = r0;  R_pf(mc) = se1;
        Hs{mc} = H;  Ks{mc} = kap;  D0{mc} = i0;  D1{mc} = i1;
    end

    % ---- Step 3: power allocation (CVX, serial) ----
    hist_w = nan(num_mc, scaIters + 1);  hist_p = nan(num_mc, scaIters + 1);
    R_w = nan(num_mc, 1);  R_p = nan(num_mc, 1);
    scaOpt = struct('order', true, 'Delta', Inf);
    if isfield(P, 'sca_opt'), scaOpt = P.sca_opt; end
    solver = 'cvx';
    if isfield(P, 'solver'), solver = P.solver; end
    switch solver
        case 'cvx',     useSCA = P.doSCA && exist('cvx_begin', 'file') > 0;  scaFun = @powerAllocSCA;
        case 'fmincon', useSCA = P.doSCA && exist('fmincon', 'file') > 0;    scaFun = @powerAllocSCA_fmincon;
        otherwise, error('P.solver must be ''cvx'' or ''fmincon''.');
    end
    if P.doSCA && ~useSCA, warning('Solver "%s" not available: comparing with FTPC power only.', solver); end
    if useSCA
        for mc = 1:num_mc
            [gc0, kc0] = clusterGains(Hs{mc}, D0{mc}, Ks{mc});
            [gc1, kc1] = clusterGains(Hs{mc}, D1{mc}, Ks{mc});
            try
                zer = cellfun(@(g) zeros(size(g)), gc0, 'UniformOutput', false);
                [~, ~, iw] = scaFun(gc0, zer, Ptot, gamma, P.Gam, sca_eta, scaIters, scaOpt);
                [~, ~, ip] = scaFun(gc1, kc1, Ptot, gamma, P.Gam, sca_eta, scaIters, scaOpt);
                hw = ratesFromPowers(iw.x_hist, gc0, kc0, Ptot);   % Wang powers, TRUE error
                hp = ratesFromPowers(ip.x_hist, gc1, kc1, Ptot);
                hist_w(mc, :) = padLast(hw, scaIters + 1);
                hist_p(mc, :) = padLast(hp, scaIters + 1);
                R_w(mc) = hw(end);  R_p(mc) = hp(end);
            catch ME
                if exist('cvx_clear', 'file'), cvx_clear; end
                warning('SCA failed for drop %d:\n%s', mc, getReport(ME, 'extended', 'hyperlinks', 'off'));
            end
        end
    end

    res = struct('R_ftpc', mean(R_ftpc), 'R_prop_ftpc', mean(R_pf), ...
                 'R_wang', mean(R_w, 'omitnan'), 'R_prop', mean(R_p, 'omitnan'), ...
                 'hist_wang', mean(hist_w, 1, 'omitnan'), 'hist_prop', mean(hist_p, 1, 'omitnan'), ...
                 'n_failed', useSCA * sum(isnan(R_w)), 'mode', 'SCA power allocation');
    if ~useSCA                                  % fallback: compare designs with FTPC power
        res.R_wang = res.R_ftpc;  res.R_prop = res.R_prop_ftpc;
        res.mode = 'FTPC power only (no SCA)';
    end
end

function [gc, kc] = clusterGains(H, des, kappa)
    N = size(H, 1);  S = numel(des.clusters);
    gc = cell(1, S);  kc = cell(1, S);
    for n = 1:S
        idx = des.clusters{n};
        w   = exp(1j * des.Phi{n}(:)) / sqrt(N);
        g   = abs(H(:, idx)' * w).^2;
        kk  = kappa(idx);  kk = kk(:);
        [gc{n}, ord] = sort(g, 'descend');
        kc{n} = kk(ord);
    end
end

function v = padLast(v, n)
    if numel(v) < n, v = [v, repmat(v(end), 1, n - numel(v))]; end
end