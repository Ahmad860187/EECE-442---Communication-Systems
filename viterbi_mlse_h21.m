function b_hat=viterbi_mlse_h21(y)
A=sqrt(2);
S=A/sqrt(2)*[ 1+1j; 1-1j; -1+1j; -1-1j ];
Ns=numel(y);
pm=zeros(4,1); prev=zeros(4,Ns); symidx=zeros(4,Ns);
for i=1:Ns
  pm_new=inf(4,1); prev_new=zeros(4,1); sym_new=zeros(4,1);
  for sidx=1:4
    for pidx=1:4
      m=pm(pidx)+abs(y(i)-(2*S(sidx)+S(pidx)))^2;
      if m<pm_new(sidx), pm_new(sidx)=m; prev_new(sidx)=pidx; sym_new(sidx)=sidx; end
    end
  end
  pm=pm_new; prev(:,i)=prev_new; symidx(:,i)=sym_new;
end
[~,st]=min(pm); path=zeros(Ns,1); path(Ns)=st;
for i=Ns:-1:2, path(i-1)=prev(path(i),i); end
xhat=S(path);
b_hat=qpsk_demod(xhat);
end
