%% HW5 Q3 (a)-(c): Pilot-based channel estimation and equalization
clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'plot_util'));
p = hw_palette();

%% Parameters
N = 128;                                % FFT size
Ng = 32;                                % CP length
K = 127;                                % k = 0..126 for (b)(c)
k = (0:N-1).';
d = load(fullfile(here, 'HW5-3-1.mat'));
Y = cellfun(@(r) fft(r(Ng+1:end).'), {d.OFDMRx1, d.OFDMRx2, d.OFDMRx3}, 'UniformOutput', false);
[Y1, Y2, Y3] = Y{:};                    % 128 x 1 each, index k + 1

%% (a) Every subcarrier is a pilot: even k -> 3-j, odd k -> 1+3j
X1 = (3 - 1j)*(mod(k, 2) == 0) + (1 + 3j)*(mod(k, 2) == 1);
H1 = Y1./X1;

fh = new_fig('q3a', [900 420]);
plot(k, abs(H1), '.-', 'Color', p.blue, 'MarkerSize', 10);
xlim([0 N-1]);
xlabel('Subcarrier index $k$'); ylabel('$|H_k^{(1)}|$');
title('Channel frequency response from OFDMRx1');
save_fig(fh, 'q3a');

%% (b) Pilots on even k (4u -> 1-3j, 4u+2 -> 3-j), linear interpolation on odd k
X2 = (1 - 3j)*(mod(k, 4) == 0) + (3 - 1j)*(mod(k, 4) == 2);
ie = 1:2:K;                             % even k = 0, 2, ..., 126
io = 2:2:K;                             % odd  k = 1, 3, ..., 125
H2 = zeros(K, 1);
H2(ie) = Y2(ie)./X2(ie);
H2(io) = (H2(io - 1) + H2(io + 1))/2;

fh = new_fig('q3b', [900 420]);
plot(0:K-1, abs(H1(1:K)), '-', 'Color', p.muted, 'LineWidth', 1); hold on;
plot(ie - 1, abs(H2(ie)), 'o', 'Color', p.blue, 'MarkerFaceColor', p.blue, 'MarkerSize', 4);
plot(io - 1, abs(H2(io)), 'o', 'Color', p.orange, 'MarkerSize', 4);
xlim([0 K-1]);
xlabel('Subcarrier index $k$'); ylabel('$|H_k^{(2)}|$');
title('Channel frequency response from OFDMRx2');
legend({'$|H_k^{(1)}|$ (reference)', 'Pilot, even $k$', 'Interpolated, odd $k$'}, 'Location', 'best');
save_fig(fh, 'q3b');

%% (c) Equalize OFDMRx3 with H1 and H2, k = 0..126
Z31 = Y3(1:K)./H1(1:K);
Z32 = Y3(1:K)./H2;

fh = new_fig('q3c', [900 460]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
Z = {Z31, Z32};
for i = 1:2
    nexttile;
    plot(real(Z{i}), imag(Z{i}), 'o', 'Color', p.blue, 'MarkerSize', 4);
    axis equal; xlim([-4 4]); ylim([-4 4]); xticks(-4:1:4); yticks(-4:1:4);
    xlabel('In-phase'); ylabel('Quadrature');
    title(sprintf('$\\hat Z_k^{(3,%d)} = Y_k^{(3)}/H_k^{(%d)}$', i, i));
end
title(tl, 'Equalized OFDMRx3, $k = 0, \ldots, 126$', 'Interpreter', 'latex', 'FontSize', 15);
save_fig(fh, 'q3c');

%% Summary
pam = @(x) min(max(2*round((x - 1)/2) + 1, -3), 3);     % nearest of -3, -1, 1, 3
qam = @(z) pam(real(z)) + 1j*pam(imag(z));              % nearest 16-QAM point
fprintf('(a) |H1| in [%.4f, %.4f]\n', min(abs(H1)), max(abs(H1)));
fprintf('(b) max |H2 - H1|: pilots %.2e, interpolated %.4f\n', ...
    max(abs(H2(ie) - H1(ie))), max(abs(H2(io) - H1(io))));
for i = 1:2
    e = Z{i} - qam(Z{i});
    fprintf('(c) Z(3,%d): max |Z - grid| = %.4f, EVM = %.2f%%, symbol errors vs Z(3,1) = %d\n', ...
        i, max(abs(e)), 100*sqrt(mean(abs(e).^2)/mean(abs(qam(Z{i})).^2)), sum(qam(Z{i}) ~= qam(Z31)));
end

% Golden data for the hardware of (d)-(g)
save(fullfile(here, 'q3_golden.mat'), 'Y2', 'Y3', 'H2', 'Z32');
