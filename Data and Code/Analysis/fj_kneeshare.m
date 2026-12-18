function [M,O]=fj_kneeshare(S,indices,w,a,K,A3,A5)
n=numel(w);e=cell(2,1);knot=a^(-2);
for j=1:2
    p=S(indices(j),:);u=cell(n,1);
    for k=1:n
        t=p{k};r=t(:,1);x=w(k)*t(:,2);
        u{k}=[(K./r).^2 x.*r.^3/A3 x.*r.^5/A5];
    end
    e{j}=vertcat(u{:});z=e{j}(:,1);
    knot=[knot;z(z>a^(-2)&z<1)];
end
z=unique([knot;1]);m=length(z)-1;U=zeros(m,2);V=U;mid=(z(1:end-1)+z(2:end))/2;
for j=1:2
    x=e{j};
    for p=1:m
        L=x(:,1)<=z(p);
        U(p,j)=sum(x(L,2));V(p,j)=sum(x(~L,3));
    end
end
w0=1+log(z)/(2*log(a));w0(1)=0;w0(end)=1;
L=U+V.*z(1:end-1);H=U+V.*z(2:end);
assert(all(L>0,'all') && (m==1 || max(abs(H(1:end-1,:)-L(2:end,:)),[],'all')<1e-8*max(H,[],'all')))
share=(V.*mid)./(U+V.*mid);determinant=V(:,2).*U(:,1)-U(:,2).*V(:,1);
M=[w0(1:end-1) w0(2:end) z(1:end-1) z(2:end) U(:,1) V(:,1) U(:,2) V(:,2) ...
    L(:,2)./L(:,1) H(:,2)./H(:,1) share 2*(share(:,2)-share(:,1)) determinant];
O=[w0 z [L;H(end,:)].*z.^1.5];
end
