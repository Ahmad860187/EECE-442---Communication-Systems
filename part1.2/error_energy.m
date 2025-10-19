function E = error_energy(x, t, xhat)
    E = trapz(t, abs(x - xhat).^2);
end
