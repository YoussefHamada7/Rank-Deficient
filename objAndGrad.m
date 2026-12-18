function [f_val, grad_phi] = objAndGrad(phi, ch, gamma, Pc)
% OBJANDGRAD  Robust beamforming objective f_robust(Phi), Eqs. (15)-(19),
% and its analytic gradient, Eqs. (20)-(26).
%
%   SINR_l^exp = u_l / v_l
%   u_l = Pc * g_l^(1-gamma)
%   v_l = (1 + kappa_l*Ptot) * sum_j g_j^-gamma
%         + Pc * sum_{b~=l} g_b^-gamma * g_l / (1 + exp(g_l - g_b))
%   f   = sum_l log2(1 + SINR_l^exp)
%
% ch fields:  kappa  (N x m channel amplitudes)   varphi (N x m channel phases)
%             N, m
%             kap_err (1 x m CSI-error levels, default 0)   -> perfect CSI = Eq. (17) of [1]
%             Ptot    (total power, default Pc)
% With kap_err = 0 and Ptot = Pc this is the original (perfect-CSI) objective.

    N = ch.N;  m = ch.m;
    phi  = phi(:);
    kerr = getOpt(ch, 'kap_err', zeros(1, m));  kerr = kerr(:).';
    Ptot = getOpt(ch, 'Ptot', Pc);
    amp  = ch.kappa;                                  % N x m

    % effective gains g_k = |h_k' w|^2 (noise-normalized), Eq. (25)
    psi = phi - ch.varphi;                            % N x m
    z   = sum(amp .* exp(1j * psi), 1);               % 1 x m
    g   = max(abs(z).^2 / N, 1e-15);                  % 1 x m

    A   = g.^(-gamma);                                % 1 x m
    sg  = sum(A);
    E   = exp(max(min(g.' - g, 60), -60));            % E(l,b) = exp(g_l - g_b)
    D   = 1 + E;
    Lam = 1 ./ D;                                     % sigmoid lambda_{b,l}, (l,b)
    Lam(1:m+1:end) = 0;

    u = Pc * g.^(1 - gamma);                                          % Eq. (17)
    v = (1 + kerr * Ptot) * sg + Pc * g .* sum(Lam .* A, 2).';        % Eq. (18)
    sinr  = u ./ v;                                                   % Eq. (16)
    f_val = sum(log2(1 + sinr));                                      % Eq. (19)

    % ---- gradient, Eqs. (20)-(24) ----
    gp = g.^(-gamma - 1);                             % 1 x m
    Uh = diag(Pc * (1 - gamma) * g.^(-gamma));        % u_hat_{l,k}, Eq. (22) (zero if l~=k)

    % l ~= k, Eq. (24)
    T1 = (-gamma * (1 + kerr * Ptot)).' * gp;                          % (l,k)
    T2 = Pc * (g.') .* (-gamma * gp .* D + A .* E) ./ D.^2;            % (l,k)
    Vh = T1 + T2;

    % l = k, Eq. (23)
    Q = A .* (1 + (1 - g.') .* E) ./ D.^2;                             % (k,b)
    Q(1:m+1:end) = 0;
    Vh(1:m+1:end) = -gamma * (1 + kerr * Ptot) .* gp + Pc * sum(Q, 2).';

    % df/dg_k, Eq. (21)
    coef  = (1 / log(2)) ./ (1 + sinr) ./ v.^2;                        % 1 x m
    W     = coef.' .* (Uh .* v.' - u.' .* Vh);                         % (l,k)
    df_dg = sum(W, 1);                                                 % 1 x m

    % dg/dphi, Eq. (26), then chain rule Eq. (20)
    dg_dphi  = (2 / N) * amp .* imag(exp(-1j * psi) .* z);             % N x m
    grad_phi = dg_dphi * df_dg.';                                      % N x 1
end