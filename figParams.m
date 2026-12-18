function P = figParams()
% FIGPARAMS  Common settings for the comparison figures. Edit here once.
    P.N = 2;  P.K = 30;  P.S = 15;  P.M = 2;   % Fig. 3 caption: K=30, S=15, Nt=2
    P.gamma   = 0.2;                           % FTPC decay factor (check with your paper)
    P.G = 6;  P.D = 8;                         % PSO swarm size / iterations (paper table)
    P.eta_ut  = 0.5;                           % eta_pen of the error-aware utility
    P.Gam     = 0.05;                          % SIC SINR threshold Gamma
    P.alpha   = 2;   P.sh_db = 4;              % path-loss exponent, shadowing std (dB)

    % User distances: r = sqrt(U(80^2, 240^2)) for every user (area-uniform, r in [80, 240]),
    % d_k = r_k / 200  ->  d in [0.4, 1.2]
    P.r_range = [80^2, 240^2];
    P.d_ref   = 200;
    P.d_range = sqrt(P.r_range) / P.d_ref;     % [0.4, 1.2]  (only used when d_mode = 'uniform')
    P.d_mode  = 'sqrtuniform';                 % 'sqrtuniform' = the draft's rule, 'uniform' = U(d_range)

    P.base_seed = 42;
    P.num_mc  = 10;                            % Monte Carlo drops per point (use 30+ for a final figure)
    P.solver  = 'cvx';                         % 'cvx' or 'fmincon' (no CVX needed, needs Optimization Toolbox)
    P.sca_opt = struct('order', true, 'Delta', Inf);   % Eq. (12c) ordering on; trust region off
    P.doSCA   = true;                          % needs CVX; false = FTPC-power comparison only
    if isappdata(0, 'figQuick') && getappdata(0, 'figQuick')   % set by runAllFigs(..., true)
        P.G = 6;  P.D = 8;  P.num_mc = 10;
    end
end