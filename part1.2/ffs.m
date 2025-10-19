function [xhat, ck, kvec, mask] = ffs(xt, t, n, T)
    t0  = (t(1) + t(end))/2;
    tau = t - t0;                       % center time

    mask = (tau >= -T/2) & (tau <= T/2);
    ts   = tau(mask);
    xs   = xt(mask);
    if numel(ts) < 3
        error('ffs: not enough samples inside the window T.');
    end

    kvec = -n:n;
    K    = numel(kvec);
    ck   = zeros(1, K);
    for ii = 1:K
        k = kvec(ii);
        integrand = xs .* exp(-1j*2*pi*k*ts/T);
        ck(ii) = (1/T) * trapz(ts, integrand);
    end

    xhat = zeros(size(tau));
    for ii = 1:K
        k = kvec(ii);
        xhat = xhat + ck(ii) * exp( 1j*2*pi*k*tau/T );
    end
    xhat = real(xhat);
    xhat = xhat(:).';    % row
    ck   = ck(:).';      % row
end
