%% HW5 Q2: Channel estimation with a Zadoff-Chu long preamble
clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'plot_util'));
p = hw_palette();

%% Parameters
N = 31;                                 % ZC length
u = 11;                                 % ZC root
Lh = 4;                                 % channel taps h_0..h_3
M = 70;                                 % m = 1..70
s = @(k) exp(-1j*pi*u*(k+1).*k/N);      % s_k, periodic in k with period N (N odd)
d = load(fullfile(here, 'HW5-2.mat'));
z = {d.RxSignal1(:), d.RxSignal2(:)};   % design 1: 1 preamble, design 2: 2 preambles

%% (a) g_v[m] with q = 0
g0 = [zc_corr(z{1}, s, N, M, 0), zc_corr(z{2}, s, N, M, 0)];
fh = new_fig('q2a', [900 600]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for v = 1:2
    nexttile;
    stem(1:M, abs(g0(:, v)), 'filled', 'Color', p.blue, 'MarkerSize', 3);
    if v == 2                           % exact taps with q = 0: g_2[4] = h_3, g_2[32] = h_0
        hold on;
        stem([Lh, N + 1], abs(g0([Lh, N + 1], v)), 'filled', 'Color', p.red, 'MarkerSize', 5);
        text(Lh + 1, abs(g0(Lh, v)), '$h_3$', 'Color', p.red, 'VerticalAlignment', 'bottom');
        text(N, abs(g0(N + 1, v)), '$h_0$', 'Color', p.red, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    end
    xlim([0 M + 1]); ylim([0 2]);
    ylabel(sprintf('$|g_%d[m]|$', v));
    title(sprintf('Design %d', v));
end
xlabel(tl, '$m$', 'Interpreter', 'latex', 'FontSize', 14);
title(tl, 'Correlation output, $q = 0$', 'Interpreter', 'latex', 'FontSize', 15);
save_fig(fh, 'q2a');

%% (b) q = Lh - 1: the first preamble acts as a CP, g_2[Lh + r] = h_r for r = 0..Lh-1
q = Lh - 1;
g2 = zc_corr(z{2}, s, N, M, q);
h = g2(q + 1 + (0:Lh-1));

fh = new_fig('q2b', [560 420]);         % half-width figure, placed next to the h_r table in the report
stem(1:M, abs(g2), 'filled', 'Color', p.blue, 'MarkerSize', 3); hold on;
stem(q + 1 + (0:Lh-1), abs(h), 'filled', 'Color', p.red, 'MarkerSize', 5);
text(q + Lh + 2, max(abs(h)), sprintf('$h_0 \\sim h_3$ ($m = %d \\sim %d$)', q + 1, q + Lh), ...
    'Color', p.red, 'VerticalAlignment', 'middle');
xlim([0 M + 1]); ylim([0 2]);
xlabel('$m$'); ylabel('$|g_2[m]|$');
title(sprintf('Design 2, $q = %d$', q));
save_fig(fh, 'q2b');

fprintf('(b) design 2, q = %d: h_r = g_2[%d + r]\n', q, q + 1);
for r = 0:Lh-1
    fprintf('    h_%d = %+.4f %+.4fj, |h_%d| = %.4f\n', r, real(h(r+1)), imag(h(r+1)), r, abs(h(r+1)));
end

% With q = 0 the output at m targets tap r = mod(m - 1, N); compare the preamble peaks with h_r
% (design 2, m = 33 is exact only because the first data symbol happens to equal s_0 = 1)
fprintf('\n    q = 0 outputs vs h_r (r = mod(m-1, N)):\n');
ms = {1:Lh, [1:Lh, N + (1:Lh)]};
for v = 1:2
    for m = ms{v}
        r = mod(m - 1, N);
        fprintf('    design %d, m = %2d: |g| = %.4f, h_%d, |g - h_%d| = %.4f\n', ...
            v, m, abs(g0(m, v)), r, r, abs(g0(m, v) - h(r + 1)));
    end
end

% Check: preamble part of the received signals rebuilt from h (it depends on the preamble only)
sp = s(0:N-1).';
e1 = max(abs(filter(h, 1, sp) - z{1}(1:N)));
e2 = max(abs(filter(h, 1, [sp; sp]) - z{2}(1:2*N)));
fprintf('\n    rebuild check: max error design 1 = %.2e, design 2 = %.2e\n', e1, e2);

%% Local functions
function g = zc_corr(z, s, N, M, q)
% g[m] = (1/N) sum_{p=0}^{N-1} z(m+p) s*(p+q), m = 1..M
g = z((1:M).' + (0:N-1))*conj(s((0:N-1).' + q))/N;
end
