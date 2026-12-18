function Phi = beamform(Hc, gamma, Pc, opts)
% BEAMFORM Constant-modulus NOMA beamforming via L-BFGS and Armijo search
% (Algorithm 1, Wang et al., Sensors 2022), robust objective Eqs. (15)-(19).
%
%   Phi = beamform(Hc, gamma, Pc)
%   Phi = beamform(Hc, gamma, Pc, opts)
%
% opts fields (all optional):
%   kap_err : 1 x m CSI-error levels kappa of the cluster's users (default 0)
%   Ptot    : total power budget (default Pc)  -> pass S*Pc for the robust model
%   T_hist, eta_tol, max_iter, alpha0, c1, beta_back, phi_init, check_grad

    if nargin < 4 || isempty(opts)
        opts = struct();
    end
    T_hist     = getOpt(opts, 'T_hist',    20);
    eta_tol    = getOpt(opts, 'eta_tol',   1e-3);
    max_iter   = getOpt(opts, 'max_iter',  80);
    alpha0     = getOpt(opts, 'alpha0',    1.0);
    c1         = getOpt(opts, 'c1',        1e-4);
    beta_back  = getOpt(opts, 'beta_back', 0.5);
    phi_init   = getOpt(opts, 'phi_init',  []);
    check_grad = getOpt(opts, 'check_grad',false);

    [N, m] = size(Hc);
    kerr = getOpt(opts, 'kap_err', zeros(1, m));  kerr = kerr(:).';
    Ptot = getOpt(opts, 'Ptot', Pc);

    if isempty(phi_init)
        phi = 2 * pi * rand(N, 1);
    else
        phi = phi_init(:);
    end

    if m == 0 || Pc <= 0
        Phi = mod(phi, 2 * pi);
        return;
    end

    if check_grad
        verifyGradient(phi, Hc, gamma, Pc, kerr, Ptot);
    end

    ch = struct('kappa', abs(Hc), 'varphi', angle(Hc), 'N', N, 'm', m, ...
                'kap_err', kerr, 'Ptot', Ptot);
    run_opts = struct('alpha0', alpha0, 'c1', c1, 'beta_back', beta_back);

    % Algorithm 1 is a MINIMIZATION scheme, so it is applied to F = -f.
    % Pairs: s = step taken, y = grad F_new - grad F_old = -(g_new - g_old).
    [f_pre, g_pre] = objAndGrad(phi, ch, gamma, Pc);
    d = g_pre;                                         % -grad F = ascent direction on f
    [step, phi, f_cur, g_cur] = armijoStep(phi, d, f_pre, g_pre, ch, gamma, Pc, run_opts);
    s = step * d;
    y = -(g_cur - g_pre);

    Y_hist = cell(1, T_hist);
    S_hist = cell(1, T_hist);
    R_hist = cell(1, T_hist);
    n_hist = 0;
    head   = 0;

    iter = 0;
    while norm(g_cur) >= eta_tol && iter < max_iter
        iter = iter + 1;

        ys = real(dot(y, s));
        if ys > 1e-12                                  % curvature condition
            head = mod(head, T_hist) + 1;
            S_hist{head} = s;
            Y_hist{head} = y;
            R_hist{head} = 1.0 / ys;
            n_hist = min(n_hist + 1, T_hist);
        end

        d = -lbfgsDirection(-g_cur, Y_hist, S_hist, R_hist, n_hist, head, T_hist);
        if real(dot(d, g_cur)) <= 0
            d = g_cur;                                 % safeguard: steepest ascent
        end

        g_old = g_cur;
        [step, phi, f_cur, g_cur] = armijoStep(phi, d, f_cur, g_cur, ch, gamma, Pc, run_opts);
        if step == 0, break; end                       % line search failed
        s = step * d;
        y = -(g_cur - g_old);
    end

    Phi = mod(phi, 2 * pi);
end