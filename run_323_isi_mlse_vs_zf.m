function run_323_isi_mlse_vs_zf()
N=1e6; EbN0dB=[-2 0 2 4 6]; Eb=1; Es=2; A=sqrt(Es/2);
Lg=5; h=[2 1]; d=3; g=zf_fir_ls(h,Lg,d);
ber_mlse=zeros(size(EbN0dB)); ber_zf=zeros(size(EbN0dB));
for k=1:numel(EbN0dB)
  EbN0=10^(EbN0dB(k)/10); N0=Eb/EbN0;
  b=randi([0 1],N,1); x=qpsk_mod(b,A); xp=[0; x(1:end-1)];
  n=sqrt(N0/2)*(randn(size(x))+1j*randn(size(x))); y=2*x+xp+n;
  bh1=viterbi_mlse_h21(y); ber_mlse(k)=mean(b(1:numel(bh1))~=bh1);
  z=conv(g,y); z=z(d+1:d+numel(x)); bh2=qpsk_demod(z);
  ber_zf(k)=mean(b(1:numel(bh2))~=bh2);
end
semilogy(EbN0dB,ber_mlse,'-o',EbN0dB,ber_zf,'-s','LineWidth',1.5); grid on;
xlabel('E_b/N_0 [dB]'); ylabel('BER');
title('3.2.3: ISI  y_i=2x_i+x_{i-1}+n_i,  QPSK  (E_b=1,E_s=2),  MLSE vs ZF (L_g=5)');
legend('MLSE (Viterbi)','ZF equalizer','Location','southwest');
end
