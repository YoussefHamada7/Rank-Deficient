function [SE, clusters, PhiAll] = evalTheta(theta, H, S, M, gamma, Ptot, ut)
% EVALTHETA  w(theta): system sum rate for relative weight theta.
%   ut : optional struct with fields eta, kappa (see clusterUsers)
    if nargin < 7 || isempty(ut), ut = struct(); end
    K     = size(H, 2);
    kappa = getOpt(ut, 'kappa', zeros(1, K));
    kappa = kappa(:).';

    Pc = Ptot / S;                                   % per-cluster budget

    clusters = clusterUsers(H, S, M, theta, gamma, Pc, ut);

    PhiAll = cell(1, numel(clusters));
    SE = 0;
    for n = 1:numel(clusters)
        idx = clusters{n};
        Hc  = H(:, idx);
        PhiAll{n} = beamform(Hc, gamma, Pc, struct('kap_err', kappa(idx), 'Ptot', Ptot));
        SE = SE + clusterRate(Hc, PhiAll{n}, gamma, Pc, S, kappa(idx).');
    end
end