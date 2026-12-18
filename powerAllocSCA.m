function [pc, rate_bits, info] = powerAllocSCA(gc, kc, Ptot, gamma, Gam, eta, maxIter, opt)
% POWERALLOCSCA  Robust power allocation by successive convex approximation,
% Eqs. (28)-(38) (Algorithm 4). Requires CVX.
%
% Inputs
%   gc{n} : estimated effective gains g_hat of cluster n's users (any order)
%   kc{n} : CSI-error levels kappa of the same users, same order as gc{n}
%   Ptot  : total power budget (same units as the noise-normalized gains)
%   gamma : FTPC decay factor (used only for the starting point, Eq. 15)
%   Gam   : SIC SINR threshold Gamma
%   eta   : convergence tolerance on the relative sum-rate change (default 1e-3)
%   opt   : optional struct
%             opt.order : true (default) adds the SIC power ordering of Eq. (12c), p_l >= p_{l-1}
%             opt.Delta : trust-region radius |p_k - pbar_k| <= Delta (Algorithm 4, default Inf = off)
% Outputs
%   pc{n}     : powers of cluster n, ordered by DESCENDING gain
%   rate_bits : expected sum rate (bps/Hz), SINR with E[I_err]
%   info      : struct with .rates (per iteration), .iters and .x_hist
%               (Kt x (iters+1) power fractions p/Ptot, column 1 = FTPC start)
%
% Notation: Psi_{n,l}(P) = 1 + g_l * sum_{r<l} p_r + kappa_l * sum_all p
%           (so that SINR_l = p_l g_l / Psi_{n,l}),  rate_l = log2(Psi + p_l g_l) - log2(Psi)
% Variables are scaled as p = Ptot * x (sum x <= 1) for numerical conditioning.

    if nargin < 6 || isempty(eta),     eta = 1e-3;   end
    if nargin < 7 || isempty(maxIter), maxIter = 30; end
    if nargin < 8 || isempty(opt),     opt = struct(); end
    useOrder = getOpt(opt, 'order', true);
    Delta    = getOpt(opt, 'Delta', Inf);
    dx       = Delta / Ptot;                        % trust region in scaled units

    S   = numel(gc);
    m   = cellfun(@numel, gc);
    Kt  = sum(m);
    off = [0, cumsum(m)];

    gs = cell(1, S);  ks = cell(1, S);  gsort = cell(1, S);
    for n = 1:S
        [gsrt, ord] = sort(gc{n}(:), 'descend');     % strongest first
        kk = kc{n}(:);
        gsort{n} = gsrt;
        gs{n} = gsrt * Ptot;                          % g scaled by Ptot
        ks{n} = kk(ord) * Ptot;                       % kappa scaled by Ptot
    end

    % starting point: FTPC, Eq. (15), budget Ptot/S per cluster
    xbar = zeros(Kt, 1);
    for n = 1:S
        w = gsort{n}.^(-gamma);
        xbar(off(n)+1:off(n+1)) = (1 / S) * w / sum(w);
    end
    r_old = expectedRate(xbar, gs, ks, off);
    rates = r_old;
    xhist = xbar;                                   % iterate 0 = FTPC start
    ln2 = log(2);

    for it = 1:maxIter
        solved = false;  status = '';
        for attempt = 1:2                              % 2nd attempt uses SeDuMi if the 1st fails numerically
        cvx_clear;                                     % drop any unfinished CVX problem
        cvx_begin quiet
            if attempt == 2, cvx_solver sedumi; end
            variable x(Kt) nonnegative                % Eq. (38)
            variable t
            Bexp = 0;
            for n = 1:S
                xn = x(off(n)+1:off(n+1));
                xb = xbar(off(n)+1:off(n+1));
                g  = gs{n};
                k  = ks{n};
                for l = 1:m(n)
                    psb = 1 + k(l) * sum(xbar);                   % Psi_{n,l}(Pbar)
                    lin = k(l) * sum(x - xbar);
                    arg = (1 + k(l) * sum(x)) / g(l) + xn(l);     % (Psi_{n,l}(P) + p_l g_l) / g_l
                    if l > 1
                        psb = psb + g(l) * sum(xb(1:l-1));
                        lin = lin + g(l) * sum(xn(1:l-1) - xb(1:l-1));
                        arg = arg + sum(xn(1:l-1));
                    end
                    % Eq. (33): concave lower bound of the rate of user l. The log argument is
                    % divided by g_l and log(g_l) added back: the same problem, but every
                    % coefficient stays O(1), which keeps the solver well conditioned.
                    Bexp = Bexp + (log(arg) + log(g(l)) - log(psb)) / ln2 - lin / (psb * ln2);
                end
            end
            maximize(t)                                % Eq. (34)
            subject to
                Bexp >= t;                             % Eq. (35)  %#ok<VUNUS>
                sum(x) <= 1;                           % Eq. (37)  %#ok<VUNUS>
                for n = 1:S
                    xn = x(off(n)+1:off(n+1));
                    g  = gs{n};
                    k  = ks{n};
                    for l = 2:m(n)                     % Eq. (36), divided by g_{l-1} (same constraint)
                        xn(l) - Gam * (1 / g(l-1) + sum(xn(1:l-1)) ...
                            + (k(l-1) / g(l-1)) * sum(x)) >= 0;   %#ok<VUNUS>
                    end
                end
                if useOrder                            % Eq. (12c): weaker user gets more power
                    for n = 1:S
                        xn = x(off(n)+1:off(n+1));
                        for l = 2:m(n)
                            xn(l) - xn(l-1) >= 0;      %#ok<VUNUS>
                        end
                    end
                end
                if isfinite(dx)                        % Algorithm 4: trust region
                    x >= xbar - dx;                    %#ok<VUNUS>
                    x <= xbar + dx;                    %#ok<VUNUS>
                end
        cvx_end
        status = cvx_status;
        if any(strcmp(status, {'Solved', 'Inaccurate/Solved'})), solved = true; break; end
        if strcmp(status, 'Infeasible'), break; end    % a retry with another solver cannot help
        end                                            % attempts

        if ~solved
            if strcmp(status, 'Infeasible')
                error('powerAllocSCA:infeasible', ...
                      'Infeasible: SIC threshold Gamma = %g cannot be met (with the power ordering) for this drop.', Gam);
            elseif it > 1                              % numerical failure after some progress
                warning('powerAllocSCA:numerical', ...
                        'CVX status "%s" at SCA iteration %d: keeping the previous iterate.', status, it);
                r_new = r_old;
                break;
            else
                error('powerAllocSCA:solver', ...
                      'CVX failed numerically on the first SCA step (status "%s"), with both solvers.', status);
            end
        end

        xbar  = x;
        xhist(:, end+1) = xbar;                    %#ok<AGROW>
        r_new = expectedRate(xbar, gs, ks, off);
        rates(end+1) = r_new;                          %#ok<AGROW>
        if abs(r_new - r_old) / max(abs(r_old), eps) < eta
            break;
        end
        r_old = r_new;
    end

    pc = cell(1, S);
    for n = 1:S
        pc{n} = Ptot * xbar(off(n)+1:off(n+1));
    end
    rate_bits = r_new;
    info = struct('rates', rates, 'iters', it, 'x_hist', xhist);
end

function r = expectedRate(x, gs, ks, off)
% True expected sum rate (bps/Hz): sum_l log2(1 + p_l g_l / Psi_{n,l}), Eq. (22) with E[I_err]
    r = 0;  xt = sum(x);
    for n = 1:numel(gs)
        xn = x(off(n)+1:off(n+1));  g = gs{n};  k = ks{n};
        for l = 1:numel(g)
            psi = 1 + k(l) * xt;
            if l > 1
                psi = psi + g(l) * sum(xn(1:l-1));
            end
            r = r + log2(psi + xn(l) * g(l)) - log2(psi);
        end
    end
end