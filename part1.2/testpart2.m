clear; close all; clc;

% Signal and grid (match Part 2)
fs = 20000;
t  = 0:1/fs:1;      % row
xt = 1.2*sin(2*pi*220*t) + 0.7*cos(2*pi*440*t) + 0.3*sin(2*pi*660*t);

% Fundamental period and fixed window
T0 = 1/220;
T  = 5*T0;          % integer multiple to reduce edge effects

% n sweep
n_list = [3 7 15 31 60 120 240];
E_vs_n = zeros(size(n_list));

fprintf('E(n,T) with fixed T = %.6f s\n', T);
for i = 1:numel(n_list)
    n = n_list(i);

    % Fourier series on window T
    [xhat, ck, kvec, mask] = ffs(xt, t, n, T);

    % Restrict to valid window for plotting and error
    tt     = t(mask);
    x_win  = xt(mask);
    xh_win = xhat(mask);

    % Error energy
    E = error_energy(x_win, tt, xh_win);
    E_vs_n(i) = E;
    fprintf('  n = %3d --> E = %.6e\n', n, E);

    % One figure per n
    figure(100 + i);
    plot(tt, x_win, 'k', 'LineWidth', 1.0, 'DisplayName','Original'); hold on; grid on;
    plot(tt, xh_win, 'r--', 'LineWidth', 1.1, 'DisplayName', sprintf('Approx n=%d', n));
    title(sprintf('Fourier Approx on T=%.6fs, n=%d, E=%.3e', T, n, E));
    xlabel('t [s]'); ylabel('Amplitude');
    xlim([tt(1), tt(1)+4*T0]);
    legend('Location','best');
end

% Energy graph E(n,T) vs n
figure(1);
plot(n_list, E_vs_n, 'o-'); grid on;
title(sprintf('E(n,T) vs n  (fixed T = %.6f s)', T));
xlabel('n'); ylabel('E(n,T) = \\int |x(t) - \\hat{x}(t)|^2 dt');

% Optional save
% save('fs_results_fixedT_varn.mat','n_list','E_vs_n','T','T0');
