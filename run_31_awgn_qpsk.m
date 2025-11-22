function run_31_awgn_qpsk()
N=1e6; R=3; snr_db=-4:2:12; Eb=1; Es=2*Eb; A=sqrt(Es/2);
ber_unc=zeros(size(snr_db)); ber_coded=ber_unc;
for k=1:numel(snr_db)
  SNRlin=10^(snr_db(k)/10); N0=Es/SNRlin;
  b=randi([0 1],N,1); x=qpsk_mod(b,A);
  n=sqrt(N0/2)*(randn(size(x))+1j*randn(size(x))); r=x+n;
  bh=qpsk_demod(r); ber_unc(k)=mean(b(1:numel(bh))~=bh);
  c=rep_encode(b,R); xc=qpsk_mod(c,A);
  nc=sqrt(N0/2)*(randn(size(xc))+1j*randn(size(xc))); rc=xc+nc;
  ch=qpsk_demod(rc); bhc=rep_decode(ch,R); ber_coded(k)=mean(b(1:numel(bhc))~=bhc);
end
semilogy(snr_db,ber_unc,'-^',snr_db,ber_coded,'-v','LineWidth',1.5); grid on;
xlabel('SNR = 10log_{10}(E_s) [dB]'); ylabel('BER');
title('QPSK over AWGN: uncoded vs repetition coded (R=3)');
legend('QPSK uncoded','QPSK rep R=3','Location','southwest');
end
