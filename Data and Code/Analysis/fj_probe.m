function [rows,bins,amp,check]=fj_probe(X,used,g,r,edges,w,Q)
used=used(:);L=length(used);
rows=zeros(L*5,14);bins=cell(L,1);amp=zeros(L,16);check=zeros(L,5);
for j=1:L
    i=used(j);sec=ceil(i/g);d=mod(i-1,g);ang=d*360/g;op=(sec-1)*g+mod(d+g/2,g)+1;
    h=X(:,:,sec);s=h.*[1 cosd(ang) sind(ang)];
    a=s(:,1);b=s(:,2)+s(:,3);y=a+b;
    [q,c]=fj_range(y);f=fj_range(a);v=fj_range(b);o=fj_range(a-b);
    x=c(:,1);n=c(:,2);h3=x.^3;h5=x.^5;
    z=[ones(size(x)) h3 h5 min(h5/10^16.13,h3/10^12.48) min(h5/10^16.13,h3/10^12.18) h3/10^12.03];
    [k,~,ii]=unique(discretize(x,edges));H=zeros(length(k),6);
    for a0=1:6,H(:,a0)=accumarray(ii,n.*z(:,a0));end
    bins{j}=[repmat([r i],length(k),1) k repmat(w,length(k),1) H];
    es=max(abs(sum(H,1)./q([7 1:5])-1));e=max(abs(q(1:5)./Q(i,1:5)-1));eo=max(abs(o(1:5)./Q(op,1:5)-1));
    check(j,:)=[r i e eo es];assert(max([e eo es])<1e-7)
    t=(j-1)*5+(1:5);value=q(1:5)';A=f(1:5)';B=v(1:5)';O=o(1:5)';
    rows(t,:)=[repmat([r i],5,1) (1:5)' repmat(w,5,1) value A B value-A-B A./value B./value O value-O w*value w*(value-A-B)];
    eq=2*q(3:5).^2./sum(n.*z(:,4:6).^2,1);
    amp(j,:)=[r i std(y,1) sqrt(sum(var(s,1,1))) q(1)^(1/3) q(2)^(1/5) q(6) q(7) q(1:5) eq];
end
bins=vertcat(bins{:});
end
