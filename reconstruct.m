function xrcon = reconstruct(t, x_sample, fs)
% Windowed-sinc interpolation around nearest sample, support = 8 on each side
    Ts = 1/fs;
    N  = numel(x_sample);
    t0 = t(1);
    tn = t0 + (0:N-1)*Ts;              % sample times (row)
    L  = 8;                             % neighbors on each side
    xr  = zeros(size(t));               % row like t

    for i = 1:numel(t)
        m  = round((t(i) - t0)/Ts) + 1; % nearest sample index
        j1 = max(1, m - L);
        j2 = min(N, m + L);
        tau = t(i) - tn(j1:j2);
        xr(i) = sum(x_sample(j1:j2) .* nsinc(fs * tau));
    end
    xrcon = xr(:).';
end
