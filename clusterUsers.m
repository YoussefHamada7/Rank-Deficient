function clusters = clusterUsers(H, S, M, theta, gamma, Pc, ut)
% CLUSTERUSERS Algorithm 2 with the modified utility (Eq. 13-14):
%     u_hat_k(n) = u_k(n) - eta * kappa_bar_n
%   u_k(n)      = mean channel correlation - theta * Jain fairness index  (Eq. 20)
%   kappa_bar_n = (kappa_k + sum of kappa over members of n) / (m_n + 1)
%
% Inputs:
%   H     - N x K noise-normalized channels (sorted descending by gain)
%   S, M  - number of clusters, max users per cluster
%   theta - relative weight (correlation vs. fairness)
%   gamma - FTPC decay factor
%   Pc    - per-cluster power budget (Ptot / S)
%   ut    - optional struct:
%             ut.eta   : aversion to low-SINR users (default 0 -> original utility)
%             ut.kappa : 1 x K CSI-error level per user, same ORDER as columns of H
%
% Output:
%   clusters - 1 x S cell array of user index vectors

    [~, K] = size(H);
    assert(S >= 1 && S <= K, 'S must satisfy 1 <= S <= K.');
    assert(M >= 1, 'M must be at least 1.');

    if nargin < 7 || isempty(ut), ut = struct(); end
    eta   = getOpt(ut, 'eta', 0);
    kappa = getOpt(ut, 'kappa', zeros(1, K));
    kappa = kappa(:).';
    assert(numel(kappa) == K, 'ut.kappa must have one entry per user (K).');

    h_norm    = sqrt(sum(abs(H).^2, 1));
    h_norm_sq = h_norm.^2;

    % Step 1: the first S users start the S clusters
    clusters = cell(1, S);
    for n = 1:S
        clusters{n} = n;
    end

    % Step 3: remaining users j = S+1 : K
    for j = (S + 1):K
        u_scores   = zeros(1, S);
        hj         = H(:, j);
        nj_norm    = h_norm(j);
        nj_norm_sq = h_norm_sq(j);

        for n = 1:S
            c_idx = clusters{n};
            m_n   = numel(c_idx);

            % correlation term
            corr_sum = 0;
            for idx = 1:m_n
                u_idx = c_idx(idx);
                hl    = H(:, u_idx);
                denom = nj_norm * h_norm(u_idx);
                if denom > 0
                    corr_sum = corr_sum + abs(hj' * hl) / denom;
                end
            end
            corr_term = corr_sum / m_n;

            % Jain's fairness term
            fair_denom = (m_n + 1) * (nj_norm_sq + sum(h_norm_sq(c_idx)));
            if fair_denom > 0
                fair_term = (nj_norm + sum(h_norm(c_idx)))^2 / fair_denom;
            else
                fair_term = 1 / (m_n + 1);
            end

            % CSI-error penalty, Eq. (13)
            kappa_bar = (kappa(j) + sum(kappa(c_idx))) / (m_n + 1);

            u_scores(n) = corr_term - theta * fair_term - eta * kappa_bar;   % u_hat_k(n)
        end

        % Preference order Omega_j (first entry = argmax of Eq. 14)
        [~, omega_j] = sort(u_scores, 'descend');

        ptr = 1;
        while ptr <= numel(omega_j)
            nj   = omega_j(ptr);
            cand = [clusters{nj}, j];

            if numel(cand) <= M
                clusters{nj} = cand;                 % fits
                break;
            else
                % cluster would hold M+1 users: test removing each one
                m_plus_1 = numel(cand);
                rates = -inf(1, m_plus_1);
                for rem_pos = 1:m_plus_1
                    trial_idx = cand;
                    trial_idx(rem_pos) = [];
                    Hc_trial  = H(:, trial_idx);
                    Phi_trial = beamform(Hc_trial, gamma, Pc, ...
                        struct('kap_err', kappa(trial_idx), 'Ptot', S * Pc));
                    rates(rem_pos) = clusterRate(Hc_trial, Phi_trial, gamma, Pc, S, kappa(trial_idx).');
                end

                [~, best_rem] = max(rates);
                removed_user  = cand(best_rem);
                cand(best_rem) = [];
                clusters{nj} = cand;

                if removed_user == j
                    ptr = ptr + 1;                   % j rejected: try next cluster
                else
                    break;                           % another user evicted, j stays
                end
            end
        end
    end
end