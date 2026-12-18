function M=fj_ampl_pair(X,Y,r)
n=size(X,3);m=size(X,1);M=zeros(n,25);
for j=1:n
    a=X(:,:,j);b=Y(:,:,j);a=a-mean(a);b=b-mean(b);
    D=sum(a.^2,1)/m;I=sum(b.^2,1)/m;C=sum(a.*b,1)/m;
    w=[1;.5;.5];H=[D*w,I*w,C*w];v=H(1);u=H(2);s=H(3);
    gain=max(0,s/max(realmin,u));
    rel=sqrt(max(0,(v-2*gain*s+u*gain^2)/v));
    corr=s/sqrt(u*v);
    ratio=sqrt(D./I);rho=C./sqrt(D.*I);fit=max(0,C./I);
    E=sqrt(max(0,1-2*fit.*C./D+fit.^2.*I./D));
    residual=sqrt(sum(sum((a-gain*b).^2,1).*w')/(m*v));
    assert(abs(residual-rel)<1e-6)
    M(j,:)=[r j sqrt(v) sqrt(u) corr gain residual sqrt(D) sqrt(I) ratio rho fit E];
end
end
