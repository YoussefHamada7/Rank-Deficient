function verifyGradient(phi, Hc, gamma, Pc, kap_err, Ptot)
% Finite-difference check of the analytic gradient (Eqs. 20-26).
    [N, m] = size(Hc);
    if nargin < 5 || isempty(kap_err), kap_err = zeros(1, m); end
    if nargin < 6 || isempty(Ptot),    Ptot = Pc;            end
    ch = struct('kappa', abs(Hc), 'varphi', angle(Hc), 'N', N, 'm', m, ...
                'kap_err', kap_err(:).', 'Ptot', Ptot);
    [~, g_ana] = objAndGrad(phi, ch, gamma, Pc);

    eps_fd = 1e-6;
    g_num = zeros(size(g_ana));
    for i = 1:numel(phi)
        dp = zeros(size(phi));
        dp(i) = eps_fd;
        fp = objAndGrad(phi + dp, ch, gamma, Pc);
        fm = objAndGrad(phi - dp, ch, gamma, Pc);
        g_num(i) = (fp - fm) / (2 * eps_fd);
    end

    rel_err = norm(g_ana(:) - g_num(:)) / max(norm(g_num), 1e-12);
    fprintf('[beamform] Gradient check relative error: %.3e\n', rel_err);
end