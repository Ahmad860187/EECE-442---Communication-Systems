function y = nsinc(u)
% Normalized sinc without toolboxes
y = ones(size(u));
nz = (u ~= 0);
y(nz) = sin(pi*u(nz))./(pi*u(nz));
end
