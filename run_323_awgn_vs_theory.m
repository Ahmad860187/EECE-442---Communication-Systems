function run_323_awgn_vs_theory()
N=1e6; EbN0dB=-2:2:12; Eb=1; Es=2; A=sqrt(Es/2);
ber=zeros(size(EbN0dB)); th=zeros(size(EbN0dB));
Q=@(x) 0.5*erfc(x/sqrt(2));
for k=1:numel(EbN0dB)
  EbN0=10^(EbN0dB(k)/10); N0=Eb/EbN0;
  b=randi([0 1],N,1); x=qpsk_mod(b,A);
  n=sqrt(N0/2)*(randn(size(x))+1j*randn(size(x))); r=x+n;
  bh=qpsk_demod(r); ber(k)=mean(b(1:numel(bh))~=bh);
  th(k)=Q(sqrt(2*EbN0));
end
semilogy(EbN0dB,ber,'-o',EbN0dB,th,'--','LineWidth',1.5); grid on;
xlabel('E_b/N_0 [dB]'); ylabel('BER'); title('3.2.3(d): QPSK AWGN baseline — sim vs theory');
legend('Simulation','Q(\surd(2E_b/N_0))','Location','southwest');
end
