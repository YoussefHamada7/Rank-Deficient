% FIG1  Achievable sum rate vs. SCA iteration index (Proposed vs. Wang [imperfect CSI])
clear; clc;
P = figParams();
sigma_e2 = 0.05;  snr_list = [10 15 20];  num_mc = 10;  nIter = 14;
cols = [0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188];  mk = {'o', 's', '^'};

figure; hold on; grid on;
for i = 1:numel(snr_list)
    res = compareSchemes(P, snr_list(i), sigma_e2, num_mc, nIter, 0);   % eta = 0: run all iterations
    if strcmp(res.mode, 'FTPC power only (no SCA)'), error('Fig. 1 needs CVX (SCA iterations).'); end
    it = 0:nIter;
    plot(it, res.hist_prop, ['-' mk{i}], 'Color', cols(i,:), 'LineWidth', 1.6, 'MarkerFaceColor', cols(i,:), ...
         'DisplayName', sprintf('Proposed (SNR = %d dB)', snr_list(i)));
    plot(it, res.hist_wang, '--', 'Color', cols(i,:), 'LineWidth', 1.2, ...
         'DisplayName', sprintf('Wang [Imperfect CSI] (SNR = %d dB)', snr_list(i)));
    drawnow;
end
xlabel('SCA Iteration Index i'); ylabel('Achievable Sum-Rate (bps/Hz)');
legend('Location', 'southeast', 'NumColumns', 2);
title(sprintf('\\sigma_e^2 = %.3g', sigma_e2));
