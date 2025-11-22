function b_hat=rep_decode(c,R)
c=c(:); N=floor(numel(c)/R)*R; c=c(1:N);
C=reshape(c,R,[]);
votes=sum(C,1);
b_hat=(votes>=ceil(R/2)).';
end
