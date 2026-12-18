% FIG3  Average sum rate vs. CSI error variance sigma_e^2 at a fixed SNR
clear; clc;
P = figParams();
snr_db = 30;  se_vec = linspace(0, 0.06, 6);  num_mc = 10;
n = numel(se_vec);  Rw = nan(1, n);  Rp = nan(1, n);  Rf = nan(1, n);

figure; hold on; grid on;
h1 = plot(nan, nan, '--s', 'Color', [0 0.447 0.741],    'LineWidth', 1.6, 'MarkerFaceColor', [0 0.447 0.741]);
h2 = plot(nan, nan, '-o',  'Color', [0.85 0.325 0.098], 'LineWidth', 1.6, 'MarkerFaceColor', [0.85 0.325 0.098]);
h3 = plot(nan, nan, ':^',  'Color', [0.466 0.674 0.188],'LineWidth', 1.6, 'MarkerFaceColor', [0.466 0.674 0.188]);
xlabel('CSI Error Variance \sigma_e^2'); ylabel('Average Sum-Rate (bps/Hz)');

for i = 1:n
    res = compareSchemes(P, snr_db, se_vec(i), num_mc);
    Rw(i) = res.R_wang;  Rp(i) = res.R_prop;  Rf(i) = res.R_ftpc;
    fprintf('sigma_e^2 %.3f | Wang %.3f | Proposed %.3f | FTPC %.3f  [%s]\n', se_vec(i), Rw(i), Rp(i), Rf(i), res.mode);
    set(h1, 'XData', se_vec(1:i), 'YData', Rw(1:i));
    set(h2, 'XData', se_vec(1:i), 'YData', Rp(1:i));
    set(h3, 'XData', se_vec(1:i), 'YData', Rf(1:i));
    drawnow;
end
legend([h1 h2 h3], {'Wang et al. (2022) [Imperfect CSI]', 'Proposed Robust Framework [Imperfect CSI]', ...
                    'FTPC Baseline [Imperfect CSI]'}, 'Location', 'northeast');
title(sprintf('K=%d, S=%d, N_t=%d, SNR=%d dB  (%s)', P.K, P.S, P.N, snr_db, res.mode));
save('fig3_results.mat', 'se_vec', 'Rw', 'Rp', 'Rf');
