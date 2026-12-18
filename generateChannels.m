function [Hhat, kappa, info] = generateChannels(N, K, p)
% GENERATECHANNELS  Imperfect-CSI channel model, Eq. (1):
%   h_k = sqrt(d_k^-alpha * 10^(chi_k/10)) * (g_hat_k + Delta_g_k)
%   g_hat_k ~ CN(0,(1-sigma_e^2) I_N),  Delta_g_k ~ CN(0, sigma_e^2 I_N),
%   chi_k (dB) ~ N(0, sigma_shadow^2)
% The BS only knows the ESTIMATE h_hat_k = sqrt(PL_k) * g_hat_k.
% Error level (expected error gain for a unit-norm beam):
%   kappa_k = (sigma_e^2 / sigma^2) * d_k^-alpha * 10^(chi_k/10)
%
% Inputs  N, K : antennas, users
%   p (struct, all optional):
%     alpha       path-loss exponent                 (default 2)
%     sigma_sh_db shadowing std in dB                (default 4)
%     sigma_e2    CSI error variance                 (default 0.025)
%     sigma2      noise variance                     (default 1)
%     d_range     [dmin dmax] user distances         (default [1 10], PLACEHOLDER)
%     d_mode      'uniform' (default) or 'sqrtuniform'
%     r2_range    [a b] for 'sqrtuniform': r = sqrt(U(a,b)), default [80^2 240^2]
%     d_ref       for 'sqrtuniform': d = r / d_ref, default 200
% Outputs
%   Hhat  : N x K noise-normalized estimated channels, sorted by descending ||h||^2
%   kappa : 1 x K error levels in the same (sorted) order
%   info  : struct with d, chi (sorted) and order (the sort permutation)
    if nargin < 3 || isempty(p), p = struct(); end
    alpha  = getOpt(p, 'alpha',       2);
    sh_db  = getOpt(p, 'sigma_sh_db', 4);
    se2    = getOpt(p, 'sigma_e2',    0.025);
    sigma2 = getOpt(p, 'sigma2',      1);
    drange = getOpt(p, 'd_range',     [1, 10]);

    d_mode = getOpt(p, 'd_mode', 'uniform');
    switch d_mode
        case 'uniform'          % d ~ U(dmin, dmax)
            d = drange(1) + (drange(2) - drange(1)) * rand(1, K);
        case 'sqrtuniform'      % r = sqrt(U(a, b)),  d = r / d_ref   (a, b = r2_range)
            ab   = getOpt(p, 'r2_range', [80^2, 240^2]);
            dref = getOpt(p, 'd_ref', 200);
            r    = sqrt(ab(1) + (ab(2) - ab(1)) * rand(1, K));
            d    = r / dref;
        otherwise
            error('d_mode must be ''uniform'' or ''sqrtuniform''.');
    end
    chi = sh_db * randn(1, K);
    PL  = d.^(-alpha) .* 10.^(chi / 10);

    ghat = sqrt(1 - se2) * (randn(N, K) + 1j*randn(N, K)) / sqrt(2);
    Hhat = (ghat .* sqrt(PL)) / sqrt(sigma2);        % noise-normalized estimate
    kappa = (se2 / sigma2) * PL;                      % Eq. below (8)

    [~, order] = sort(sum(abs(Hhat).^2, 1), 'descend');
    Hhat  = Hhat(:, order);
    kappa = kappa(order);
    info  = struct('d', d(order), 'chi', chi(order), 'order', order);
end