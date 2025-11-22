function run_compare_schemes()
N=3e5; EbN0dB=-2:2:12;
berB=zeros(size(EbN0dB)); berQ=berB; ber8=berB; ber16=berB;
for k=1:numel(EbN0dB)
  EbN0=10^(EbN0dB(k)/10); N0=1/EbN0;
  % BPSK
  b=randi([0 1],N,1); s=bpsk_mod(b,1);
  n=sqrt(N0/2)*(randn(size(s))+1j*randn(size(s))); r=s+n;
  bh=bpsk_demod(real(r)); berB(k)=mean(b~=bh);
  % QPSK
  b=randi([0 1],N,1); x=qpsk_mod(b,1);
  n=sqrt(N0/2)*(randn(size(x))+1j*randn(size(x))); r=x+n;
  bh=qpsk_demod(r); berQ(k)=mean(b(1:numel(bh))~=bh);
  % 8-PSK
  M=8; m=randi([0 M-1],N/3,1); s=exp(1j*(2*pi*m/M));
  n=sqrt(N0/2)*(randn(size(s))+1j*randn(size(s))); r=s+n;
  mh=mod(round(angle(r)/(2*pi/M)),M);
  ber8(k)=mean(de2bi(m,3,'left-msb')~=de2bi(mh,3,'left-msb'),'all');
  % 16-QAM Gray (simple slicer)
  M=16; b=randi([0 1],N,1); bs=reshape(b,4,[]).';
  I=(2*bs(:,1)-1)*2 + (2*bs(:,2)-1);
end
end

  Q=(2*bs(:,3)-1)*2 + (2*bs(:,4)-1);
  s16=(I+1j*Q)/sqrt(10);
  n=sqrt(N0/2)*(randn(size(s16))+1j*randn(size(s16))); r=s16+n;
  I2=real(r)*sqrt(10); Q2=imag(r)*sqrt(10);
  Imsb=I2>=0; Ilsb=abs(I2)<=2; Qmsb=Q2>=0; Qlsb=abs(Q2)<=2;
  bh=[Imsb Ilsb Qmsb Qlsb].'; bh=bh(:);
  ber16(k)=mean(b(1:numel(bh))~=bh);
end
semilogy(EbN0dB,berB,'-o',EbN0dB,berQ,'-^',EbN0dB,ber8,'-s',EbN0dB,ber16,'-v','LineWidth',1.5);
grid on; xlabel('E_b/N_0 [dB]'); ylabel('BER'); title('Uncoded BER comparison at fixed E_b/N_0');
legend('BPSK','QPSK','8-PSK','16-QAM','Location','southwest');
end
