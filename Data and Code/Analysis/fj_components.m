function [Z,M,record,agreement]=fj_components(X,g,r)
n=size(X,3);m=size(X,1);t=(0:g-1)'*360/g;u=cosd(t);v=sind(t);
V=[ones(g,1),u,v];Z=zeros(n*g,6);M=zeros(n,6);record=zeros(n,15);
test=1+[0 1 g/4-1 g/2 3*g/4 g-4];
for j=1:n
    x=X(:,:,j);mu=mean(x,1);x=x-mu;C=x'*x/m;
    id=(j-1)*g+(1:g);
    M(j,:)=[diag(C)' C(1,2) C(1,3) C(2,3)];
    Z(id,:)=[ones(g,1) u.^2 v.^2 2*u 2*v 2*u.*v].*M(j,:);
    direct=sum((x*V(test,:)').^2,1)'/m;
    e=max(abs(direct-sum(Z(id(test),:),2)))/max(realmin,max(direct));
    record(j,:)=[r j m mu M(j,:) e max(direct) min(direct)];assert(e<1e-9)
end
h=sum(Z,2);C=fj_reflection(h,g);v=[sum(Z(:,1:3),2),Z(:,4:6)];
agreement=max(abs(v-C),[],'all')/max(h);assert(agreement<1e-10)
end
