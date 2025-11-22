function s=bpsk_mod(b,A)
if nargin<2, A=1; end
b=b(:);
s=(2*b-1)*A;
end
