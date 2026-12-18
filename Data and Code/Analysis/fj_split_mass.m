function [t,order,buckets]=fj_split_mass(P,Q,U,V,d,order)
tm=tic;ng=size(P,2)/3;
assert(ng<=11&&d>0&&d<ng&&ng==round(ng)&&27^ng<flintmax)
if nargin<6
    amp=zeros(ng,1);
    for j=1:ng
        k=3*j-2:3*j;
        A=P(:,k);A=A-mean(A,2);B=Q(:,k);B=B-mean(B,2);
        amp(j)=sum(max(A)-min(A)+max(B)-min(B));
    end
    [~,order]=sort(amp,'descend');
end
assert(isequal(sort(order(:)),(1:ng)'))
index=reshape(1:3*ng,3,ng);L=index(:,order(1:d));L=L(:)';R=index(:,order(d+1:end));R=R(:)';
n=10^d;m=10^(ng-d);seg=4096;
tol=2e-10*max(sum([P;Q],2))/3;
k1=gap(P(:,R),U(:,R));k2=gap(Q(:,R),V(:,R));
aP=sum(P(:,R),2)'/3;aQ=sum(Q(:,R),2)'/3;
key=zeros(n,1);cutA=key;cutB=key;w=key;
for j=1:seg:n
    seq=j:min(n,j+seg-1);
    [x,r]=fj_allocation(d,j-1,numel(seq));w(seq)=r;
    [a,i]=max(x*P(:,L)'+aP,[],2);[b,h]=max(x*Q(:,L)'+aQ,[],2);
    a=a-reshape(aP(i),[],1);b=b-reshape(aQ(h),[],1);
    upperA=max(x*U(:,L)'+k1(i,:),[],2);
    upperB=max(x*V(:,L)'+k2(h,:),[],2);
    cutA(seq)=upperB-a+tol;cutB(seq)=b-upperA-tol;
    key(seq)=(h-1)*size(P,1)+i;
end
assert(all(cutA>=cutB-1e-12)&&sum(w)==27^d)
[tail,mult]=fj_allocation(ng-d);M=sum(mult);assert(M==27^(ng-d))
[code,ix]=sort(key);split=[1;find(diff(code))+1;n+1];
buckets=zeros(numel(split)-1,8);
for j=1:size(buckets,1)
    seq=ix(split(j):split(j+1)-1);c=code(split(j));
    i=mod(c-1,size(P,1))+1;h=ceil(c/size(P,1));
    z=tail*(P(i,R)-Q(h,R))';
    [q,u]=sort(z);[val,l]=unique(q,'last');cum=cumsum(mult(u));
    cdf=[0;cum(l)];edges=[-Inf;val;Inf];
    yesA=M-cdf(discretize(cutA(seq),edges));
    yesB=cdf(discretize(cutB(seq),edges,'IncludedEdge','right'));
    assert(all(yesA+yesB<=M))
    total=sum(w(seq))*M;sA=w(seq)'*yesA;sB=w(seq)'*yesB;
    buckets(j,:)=[i h numel(seq) total sA sB total-sA-sB sum(w(seq))];
end
v=sum(buckets,1);assert(v(4)==27^ng && v(4)==sum(v(5:7)) && v(3)==n)
t=[ng d n m size(buckets,1) v(4:7) v(5)/v(4) 1-v(6)/v(4) v(7)/v(4) tol toc(tm)];
end
function a=gap(P,U)
a=zeros(size(P,1),size(U,1));
for i=1:size(P,1)
    y=reshape(U-P(i,:),size(U,1),3,[]);
    a(i,:)=sum(max(y,[],2),3)';
end
end
