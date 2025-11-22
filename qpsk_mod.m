function x=qpsk_mod(b,A)
if nargin<2, A=sqrt(2); end
b=b(:); if mod(numel(b),2)~=0, b=[b;0]; end
B=reshape(b,2,[]);
I=2*B(1,:)-1; Q=2*B(2,:)-1;
x=A*(I+1j*Q)/sqrt(2); x=x.';
end
