function [step, phi_best, f_best, g_best] = armijoStep(phi, d, f0, g0, ch, gamma, Pc, opts)
    step = opts.alpha0;
    slope = real(dot(g0, d));
    if slope <= 0
        d = g0;
        slope = real(dot(g0, d));
    end

    for k = 1:25 %#ok<FXUP>
        phi_try = phi + step * d;
        [f_try, g_try] = objAndGrad(phi_try, ch, gamma, Pc);
        if f_try >= f0 + opts.c1 * step * slope
            phi_best = phi_try;
            f_best = f_try;
            g_best = g_try;
            return;
        end
        step = step * opts.beta_back;
    end

    phi_try = phi + step * d;
    [f_try, g_try] = objAndGrad(phi_try, ch, gamma, Pc);
    if f_try >= f0
        phi_best = phi_try;
        f_best = f_try;
        g_best = g_try;
    else
        step = 0;
        phi_best = phi;
        f_best = f0;
        g_best = g0;
    end
end