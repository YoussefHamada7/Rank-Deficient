function R = clusterRate(Hc, Phi, gamma, Pc, S, kap)
% Sum rate of one cluster (Eqs. 8, 10, 14) with CSI-error interference (Eq. 7).
%   S   : number of clusters (error leaks from all clusters), default 1
%   kap : m x 1 CSI-error level of the cluster's users, default 0 (perfect CSI)
    N = size(Hc, 1);
    m = size(Hc, 2);
    if nargin < 5 || isempty(S),   S = 1;          end
    if nargin < 6 || isempty(kap), kap = zeros(m, 1); end
    kap = kap(:);

    w = exp(1j*Phi(:)) / sqrt(N);                    % constant-modulus beam
    g = abs(Hc' * w).^2;                             % m x 1 normalized gains

    p = Pc * g.^(-gamma) / sum(g.^(-gamma));         % FTPC power, Eq. (14)

    R = 0;
    for l = 1:m
        interf = 0;
        for b = [1:l-1, l+1:m]
            if g(b) > g(l)                           % lambda^{b,l} = 1
                interf = interf + p(b) * g(l);
            end
        end
        I_err = kap(l) * Pc * S;                     % expected CSI-error interference
        sinr  = p(l) * g(l) / (1 + interf + I_err);  % Eq. (7)
        R = R + log2(1 + sinr);
    end
end