function g=zf_fir_ls(h,Lg,d)
h=h(:).'; Lh=numel(h);
H=zeros(Lg+Lh-1,Lg);
for col=1:Lg
  H(col:col+Lh-1,col)=h.';
end
e=zeros(Lg+Lh-1,1); e(d)=1;
g=(H'*H)\(H'*e);
end
