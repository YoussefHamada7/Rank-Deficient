function r = lbfgsDirection(q, Y_hist, S_hist, R_hist, n_hist, head, cap)
% LBFGSDIRECTION  Standard L-BFGS two-loop recursion (Algorithm 1, lines 23-40).
%   Returns r = H_k * q, where H_k is the limited-memory inverse-Hessian estimate.
%   The history is for the MINIMIZATION problem F = -f:
%     S_hist{i} = s_i = step actually taken      (Phi_{i+1} - Phi_i)
%     Y_hist{i} = y_i = gradient difference      (grad F_{i+1} - grad F_i)
%     R_hist{i} = rho_i = 1 / (y_i' * s_i)
%   Initial scaling gamma_k = s'y / y'y (standard H0).
%   Call as   d = -lbfgsDirection(-g_f, ...)   for an ascent direction on f.
    alphas = zeros(n_hist, 1);
    for k = 1:n_hist                                   % back-propagating loop
        idx = mod(head - k, cap) + 1;
        alphas(k) = R_hist{idx} * real(dot(S_hist{idx}, q));
        q = q - alphas(k) * Y_hist{idx};
    end

    if n_hist > 0
        s_last = S_hist{head};
        y_last = Y_hist{head};
        yy = real(dot(y_last, y_last));
        if yy > 1e-15
            scale = real(dot(s_last, y_last)) / yy;
        else
            scale = 1.0;
        end
        r = scale * q;
    else
        r = q;
    end

    for k = n_hist:-1:1                                % forward-propagating loop
        idx = mod(head - k, cap) + 1;
        beta = R_hist{idx} * real(dot(Y_hist{idx}, r));
        r = r + (alphas(k) - beta) * S_hist{idx};
    end
end