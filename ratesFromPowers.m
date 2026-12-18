function h = ratesFromPowers(xh, gc, kc, Ptot)
% RATESFROMPOWERS  Expected sum rate (bps/Hz) of power allocations under a GIVEN CSI error.
%   xh    : Kt x T matrix of power fractions p/Ptot (columns = iterates)
%   gc{n} : gains of cluster n's users, sorted DESCENDING
%   kc{n} : CSI-error levels kappa of the same users (same order)
%   Ptot  : total power budget
% SINR_l = p_l g_l / (1 + g_l * sum_{r<l} p_r + kappa_l * sum_all p)   (Eqs. 7-9, 22)
    S = numel(gc);  m = cellfun(@numel, gc);  off = [0, cumsum(m)];
    h = zeros(1, size(xh, 2));
    for it = 1:size(xh, 2)
        p  = Ptot * xh(:, it);
        pt = sum(p);
        r  = 0;
        for n = 1:S
            pn = p(off(n)+1:off(n+1));  g = gc{n};  k = kc{n};
            for l = 1:m(n)
                psi = 1 + k(l) * pt;
                if l > 1, psi = psi + g(l) * sum(pn(1:l-1)); end
                r = r + log2(psi + pn(l) * g(l)) - log2(psi);
            end
        end
        h(it) = r;
    end
end
