function b_hat=qpsk_demod(x)
x=x(:);
I=real(x)>=0; Q=imag(x)>=0;
b_hat=[I Q].'; b_hat=b_hat(:);
end
