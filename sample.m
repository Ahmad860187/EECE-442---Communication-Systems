function [t_sample, x_sample] = sample(t, xt, fs)
% Row-vector, reproducible sampling at rate fs over [t(1), t(end)]
    Ts = 1/fs;
    t_sample = t(1):Ts:t(end);
    x_sample = interp1(t, xt, t_sample, 'linear', 'extrap');
    % enforce row vectors
    t_sample = t_sample(:).';
    x_sample = x_sample(:).';
end
