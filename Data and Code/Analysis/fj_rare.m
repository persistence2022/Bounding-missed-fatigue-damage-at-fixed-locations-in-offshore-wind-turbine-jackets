function r=fj_rare(X,law)
[peak,i]=max(sum(X,2)/3);n=size(X,1);
h=sum(max(reshape(X-X(i,:),n,3,[]),[],2),3);
ix=find(h>=-1e-10*peak);assert(isequal(ix,[2913;2914])&&i==2914)
j=ix(1);h(ix)=-Inf;exclusion=max(h)/peak;
P=X(j,:);Q=X(i,:);[lo,hi]=fj_share_ratio(Q,P);
t=fj_split_mass(P,Q,P,Q,6);
a=t(7)/t(6);b=(t(6)-t(8))/t(6);
r=[law i j peak exclusion t(6:9) a b t(13) max(0,1-hi) max(0,1-lo) exp(2e4*log1p(-b)) exp(2e4*log1p(-a))];
end
