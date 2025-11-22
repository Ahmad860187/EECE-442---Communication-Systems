function run_322_zf()
N=1e6; EbN0dB=[-2 0 2 4 6]; Eb=1; Es=2; A=sqrt(Es/2);
Lg=5; h=[2 1]; d=3; g=zf_fir_ls(h,Lg,d); ber=zeros(size(EbN0dB));
for k=1:numel(EbN0dB)
  EbN0=10^(EbN0dB(k)/10); N0=Eb/EbN0;
  b=randi([0 1],N,1); x=qpsk_mod(b,A); xp=[0; x(1:end-1)];
  n=sqrt(N0/2)*(randn(size(x))+1j*randn(size(x))); y=2*x+xp+n;
  z=conv(g,y); z=z(d+1:d+numel(x));
  bh=qpsk_demod(z); ber(k)=mean(b(1:numel(bh))~=bh);
end
semilogy(EbN0dB,ber,'-s','LineWidth',1.5); grid on;
xlabel('E_b/N_0 [dB]'); ylabel('BER'); title('3.2.2: ISI  y_i=2x_i+x_{i-1}+n_i,  QPSK,  ZF equalizer (L_g=5)');
end
