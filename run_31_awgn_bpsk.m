function run_31_awgn_bpsk()
N=1e6; R=3; snr_db=-4:2:10; Es=1; A=sqrt(Es);
ber_unc=zeros(size(snr_db)); ber_coded=ber_unc;
for k=1:numel(snr_db)
  SNRlin=10^(snr_db(k)/10); N0=Es/SNRlin;
  b=randi([0 1],N,1); s=bpsk_mod(b,A);
  n=sqrt(N0/2)*(randn(size(s))+1j*randn(size(s))); r=real(s+n);
  bh=bpsk_demod(r); ber_unc(k)=mean(b~=bh);
  c=rep_encode(b,R); sc=bpsk_mod(c,A);
  nc=sqrt(N0/2)*(randn(size(sc))+1j*randn(size(sc))); rc=real(sc+nc);
  ch=bpsk_demod(rc); bhc=rep_decode(ch,R); ber_coded(k)=mean(b~=bhc);
end
semilogy(snr_db,ber_unc,'-o',snr_db,ber_coded,'-s','LineWidth',1.5); grid on;
xlabel('SNR = 10log_{10}(E_s) [dB]'); ylabel('BER');
title('BPSK over AWGN: uncoded vs repetition coded (R=3)');
legend('BPSK uncoded','BPSK rep R=3','Location','southwest');
end
