% FIG4  Heat map of the sum-rate gain  dR = R_proposed - R_Wang  over SNR x sigma_e^2
clear; clc;
P = figParams();
snr_g = 5:5:30;  se_g = 0:0.01:0.06;  num_mc = 10;
dR = nan(numel(se_g), numel(snr_g));


for i = 1:numel(se_g)
    for j = 1:numel(snr_g)
        res = compareSchemes(P, snr_g(j), se_g(i), num_mc);
        dR(i, j) = res.R_prop - res.R_wang;
        fprintf('sigma_e^2 %.2f | SNR %2d dB | dR = %+.3f bps/Hz\n', se_g(i), snr_g(j), dR(i, j));
        save('fig4_partial.mat', 'snr_g', 'se_g', 'dR');
    end
end

[xq, yq] = meshgrid(linspace(snr_g(1), snr_g(end), 120), linspace(se_g(1), se_g(end), 120));
Z = interp2(snr_g, se_g, dR, xq, yq, 'cubic');
figure; pcolor(xq, yq, Z); shading interp; hold on;
[C, hc] = contour(xq, yq, Z, 5, '--w');  clabel(C, hc, 'Color', 'w', 'FontSize', 8);
colormap(parula);  cb = colorbar;
cb.Label.String = 'Sum-Rate Gain \DeltaR = R_{prop} - R_{Wang} (bps/Hz)';
xlabel('Transmit SNR P_{tot}/\sigma^2 (dB)'); ylabel('CSI Error Variance \sigma_e^2');
title(res.mode);
