clear; close all; clc;


f0 = 1000; 
t  = 0:1e-5:0.01;
x  = cos(2*pi*f0*t);


fs1 = 1000; 
[t1, x1] = sample(t, x, fs1);
xr1      = reconstruct(t, x1, fs1);


fs2 = 4000; 
[t2, x2] = sample(t, x, fs2);
xr2      = reconstruct(t, x2, fs2);


figure(1);
plot(t, x, 'b', 'DisplayName','Original'); hold on; grid on;
plot(t, xr1, 'r--', 'DisplayName','Reconstructed');
plot(t1, x1, 'o', 'Color',[0.85 0 0], 'MarkerFaceColor',[0.85 0 0], ...
     'MarkerSize',4, 'LineStyle','none', 'DisplayName','Samples');
title('Below Nyquist (Aliased)');
xlabel('t [s]'); ylabel('x');
xlim([0 0.01]);
legend('Location','best');

figure(2);
plot(t, x, 'b', 'DisplayName','Original'); hold on; grid on;
plot(t, xr2, 'g--', 'DisplayName','Reconstructed');
plot(t2, x2, 'o', 'Color',[0.85 0 0], 'MarkerFaceColor',[0.85 0 0], ...
     'MarkerSize',4, 'LineStyle','none', 'DisplayName','Samples');
title('Above Nyquist (Proper Sampling)');
xlabel('t [s]'); ylabel('x');
xlim([0 0.01]);
legend('Location','best');
