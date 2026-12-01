%% HW5 Q1: Ambiguity of CFO estimation with a repeated preamble
clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'plot_util'));

%% Parameters
N = 128;                                % FFT size
Ng = 32;                                % CP length
eps0 = 6.7;                             % true CFO normalized to the subcarrier spacing (TA correction: 7.7 -> 6.7)
s = load(fullfile(here, 'HW5-1.mat'));
x = s.OFDMTx(:);                        % 640 x 1: preamble (CP + 4 x N/4) + 3 OFDM symbols
n = (1:numel(x)).';
y = x.*exp(1j*2*pi*eps0*n/N);           % df*n*Ts = eps*n/N

%% (a)(b) R = 96, L = 64
[phi1, nh1, eh1] = dc_est(y, 96, 64, N);
plot_dc(phi1, nh1, 96, 64, 'q1a');
report('(a)(b)', phi1, nh1, eh1, 96, 64, N, eps0);

%% (c)(d) R = 128, L = 32
[phi2, nh2, eh2] = dc_est(y, 128, 32, N);
plot_dc(phi2, nh2, 128, 32, 'q1c');
report('(c)(d)', phi2, nh2, eh2, 128, 32, N, eps0);

%% (e) Integer CFO from the known preamble spectrum after fractional compensation
X = fft(x(Ng+1:Ng+N));                  % known preamble spectrum, non-zero only on k = 0, 4, 8, ...
Y = fft(y(Ng+1:Ng+N).*exp(-1j*2*pi*eh2*(Ng+1:Ng+N).'/N));
d = -N/2:N/2-1;                         % candidate integer shifts
J = arrayfun(@(dd) abs(sum(Y.*conj(circshift(X, dd)))), d);
[Js, is] = sort(J, 'descend');
fprintf('\n(e) integer search on fft(y(33:160)) after removing eps_hat = %.4f (L = 32)\n', eh2);
fprintf('    best d = %+d (J = %.4f), runner-up d = %+d (J = %.4f)\n', d(is(1)), Js(1), d(is(2)), Js(2));
fprintf('    eps_hat = %.4f %+d = %.4f (true %.4f)\n', eh2, d(is(1)), eh2 + d(is(1)), eps0);

p = hw_palette();
fh = new_fig('q1e', [900 380]);
stem(d, J, 'filled', 'Color', p.blue, 'MarkerSize', 3); hold on;
stem(d(is(1)), Js(1), 'filled', 'Color', p.red, 'MarkerSize', 6);
text(d(is(1)) + 2, Js(1), sprintf('$d = %+d$', d(is(1))), 'Color', p.red, 'VerticalAlignment', 'bottom');
xlim([d(1) d(end)]); xticks(-64:8:64); ylim([0 1.15*Js(1)]);
xlabel('Integer shift $d$'); ylabel('$J(d)$');
title('Integer CFO search after fractional compensation');
save_fig(fh, 'q1e');

%% Local functions
function [phi, nh, eh] = dc_est(y, R, L, N)
% phi(n) = |sum_{r=0}^{R-1} y(n-r) y*(n-r-L)|, y = 0 outside the record
y = [y; zeros(R, 1)];                   % zero tail so the trailing edge is visible
c = filter(ones(R, 1), 1, y.*conj([zeros(L, 1); y(1:end-L)]));
phi = abs(c);
[~, nh] = max(phi);
eh = N/(2*pi*L)*angle(c(nh));
end

function plot_dc(phi, nh, R, L, name)
p = hw_palette();
fh = new_fig(name, [900 420]);
plot(1:numel(phi), phi, 'Color', p.blue); hold on;
plot(nh, phi(nh), 'o', 'Color', p.red, 'MarkerFaceColor', p.red);
text(nh + 10, phi(nh), sprintf('$\\hat n_{DC} = %d$, $\\Phi_{DC} = %.4f$', nh, phi(nh)), ...
    'Color', p.red, 'VerticalAlignment', 'bottom');
xlim([1 numel(phi)]); ylim([0 1.15*phi(nh)]);    % headroom keeps the label clear of the title
xlabel('$n$'); ylabel('$\Phi_{DC}(n)$');
title(sprintf('Delay and correlate, $R = %d$, $L = %d$', R, L));
save_fig(fh, name);
end

function report(tag, phi, nh, eh, R, L, N, eps0)
fprintf('%s R = %d, L = %d\n', tag, R, L);
fprintf('    n_hat = %d, Phi_DC(n_hat) = %.4f\n', nh, phi(nh));
fprintf('    eps_hat = %.4f, unambiguous range |eps| < N/(2L) = %g, eps - eps_hat = %.4f\n', ...
    eh, N/(2*L), eps0 - eh);
end
