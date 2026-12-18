% FIG2  Average sum rate vs. transmit SNR P_tot/sigma^2 at a fixed CSI error variance
clear; clc;
P = figParams();
sigma_e2 = 0.05;  snr_vec = 5:5:30;  num_mc = 10;
n = numel(snr_vec);  Rw = nan(1, n);  Rp = nan(1, n);  Rf = nan(1, n);

figure; hold on; grid on;
h1 = plot(nan, nan, '--s', 'LineWidth', 1.6, 'MarkerFaceColor', [0 0.447 0.741]);
h2 = plot(nan, nan, '-o',  'LineWidth', 1.6, 'MarkerFaceColor', [0.85 0.325 0.098]);
h3 = plot(nan, nan, ':^',  'LineWidth', 1.6, 'MarkerFaceColor', [0.466 0.674 0.188]);
set(h1, 'Color', [0 0.447 0.741]);  set(h2, 'Color', [0.85 0.325 0.098]);  set(h3, 'Color', [0.466 0.674 0.188]);
xlabel('Transmit SNR P_{tot}/\sigma^2 (dB)'); ylabel('Average Sum-Rate (bps/Hz)');

for i = 1:n
    res = compareSchemes(P, snr_vec(i), sigma_e2, num_mc);
    Rw(i) = res.R_wang;  Rp(i) = res.R_prop;  Rf(i) = res.R_ftpc;
    fprintf('SNR %2d dB | Wang %.3f | Proposed %.3f | FTPC %.3f  [%s]\n', snr_vec(i), Rw(i), Rp(i), Rf(i), res.mode);
    set(h1, 'XData', snr_vec(1:i), 'YData', Rw(1:i));
    set(h2, 'XData', snr_vec(1:i), 'YData', Rp(1:i));
    set(h3, 'XData', snr_vec(1:i), 'YData', Rf(1:i));
    drawnow;
end
legend([h1 h2 h3], {'Wang et al. (2022) [Imperfect CSI]', 'Proposed Robust Framework [Imperfect CSI]', ...
                    'FTPC Baseline [Imperfect CSI]'}, 'Location', 'southeast');
title(sprintf('\\sigma_e^2 = %.3g  (%s)', sigma_e2, res.mode));
save('fig2_results.mat', 'snr_vec', 'Rw', 'Rp', 'Rf');
