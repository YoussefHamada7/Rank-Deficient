function [theta_star, SE_star, pso_info] = psoClustering(H, S, M, gamma, Ptot, G, D, theta_bounds, seed, ut)
% PSOCLUSTERING Algorithm 3 (PSO-based optimal user clustering), w(theta) = evalTheta.
%   ut : optional struct (eta, kappa) for the modified utility, see clusterUsers
% Outputs:
%   theta_star, SE_star, and pso_info with .ebest .pbest .curve_max
%   plus .clusters and .Phi of the best particle (reused by Step 3)

    if nargin < 8 || isempty(theta_bounds), theta_bounds = [0, 1]; end
    if nargin >= 9 && ~isempty(seed), rng(seed); end
    if nargin < 10 || isempty(ut), ut = struct(); end

    tmin = theta_bounds(1);
    tmax = theta_bounds(2);

    theta_g = tmin + (tmax - tmin) * rand(G, 1);
    pbest   = theta_g;
    ebest   = zeros(G, 1);
    cl      = cell(G, 1);
    ph      = cell(G, 1);

    for g = 1:G
        [ebest(g), cl{g}, ph{g}] = evalTheta(theta_g(g), H, S, M, gamma, Ptot, ut);
    end

    [SE_star, best_idx] = max(ebest);
    theta_star = pbest(best_idx);
    curve_max = zeros(1, D);

    for t = 1:D
        for g = 1:G
            delta = rand();
            cand_theta = 0.5 * (pbest(g) + theta_star) + delta * (pbest(g) - theta_star);
            theta_g(g) = min(max(cand_theta, tmin), tmax);

            [e_g, c_g, p_g] = evalTheta(theta_g(g), H, S, M, gamma, Ptot, ut);

            if e_g > ebest(g)
                pbest(g) = theta_g(g);
                ebest(g) = e_g;
                cl{g} = c_g;
                ph{g} = p_g;
            end
        end

        [SE_star, best_idx] = max(ebest);
        theta_star = pbest(best_idx);
        curve_max(t) = SE_star;
    end

    pso_info = struct('ebest', ebest, 'pbest', pbest, 'curve_max', curve_max, ...
                      'clusters', {cl{best_idx}}, 'Phi', {ph{best_idx}});
end