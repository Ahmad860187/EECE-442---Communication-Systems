clear; close all; clc;

% Signal and grid (match Part 2)
fs = 20000;
t  = 0:1/fs:1;      % row
xt = 1.2*sin(2*pi*220*t) + 0.7*cos(2*pi*440*t) + 0.3*sin(2*pi*660*t);

% Fundamental period and T sweep
T0 = 1/220;
T_list = T0 * [1 2 5 10 20];   % integer multiples recommended

% Choose a sufficiently large n (per brief)
n_fixed = 240;

E_vs_T = zeros(size(T_list));

fprintf('E(n,T) with fixed n = %d\n', n_fixed);
for j = 1:numel(T_list)
    T = T_list(j);

    % Fourier series on window T
    [xhat, ck, kvec, mask] = ffs(xt, t, n_fixed, T);

    % Restrict to valid window for plotting and error
    tt     = t(mask);
    x_win  = xt(mask);
    xh_win = xhat(mask);

    % Error energy
    E = error_energy(x_win, tt, xh_win);
    E_vs_T(j) = E;
    fprintf('  T = %8.6f s --> E = %.6e\n', T, E);

    % One figure per T
    figure(200 + j);
    plot(tt, x_win, 'k', 'LineWidth', 1.0, 'DisplayName','Original'); hold on; grid on;
    plot(tt, xh_win, 'b--', 'LineWidth', 1.1, 'DisplayName', sprintf('Approx T=%.6fs', T));
    title(sprintf('Fourier Approx at n=%d, T=%.6fs, E=%.3e', n_fixed, T, E));
    xlabel('t [s]'); ylabel('Amplitude');
    xlim([tt(1), tt(1)+4*T0]);
    legend('Location','best');
end

% Energy graph E(n,T) vs T
figure(2);
plot(T_list, E_vs_T, 's-'); grid on;
title(sprintf('E(n,T) vs T  (fixed n = %d)', n_fixed));
xlabel('T [s]'); ylabel('E(n,T) = \\int |x(t) - \\hat{x}(t)|^2 dt');

% Optional save
% save('fs_results_fixedn_varT.mat','T_list','E_vs_T','n_fixed','T0');
