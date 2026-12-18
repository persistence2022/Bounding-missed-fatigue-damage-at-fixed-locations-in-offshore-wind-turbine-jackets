function [rad,weights,err]=fj_error_ball(D)
n=size(D,1);assert(isequal(size(D),[n n])&&n<=5&&n>=1)
assert(min(D,[],'all')>=0 && all(diag(D)==0) && isequal(D,D'))
m=2^n-1;Z=logical(fliplr(dec2bin(1:m,n)-'0'));scale=max(D(:));if scale==0,scale=1;end
E=D/scale;w=zeros(m,n);ok=false(m,1);
for r=1:m
    ix=find(Z(r,:));k=length(ix);
    H=[E(ix,ix) ones(k,1);ones(1,k) 0];
    if rcond(H)<1e-14,continue,end
    t=H\[zeros(k,1);1];
    if min(t(1:k)) < -1e-10,continue,end
    t=max(t(1:k),0);w(r,ix)=t/sum(t);ok(r)=true;
end
d=w*E;val=sum(d.*w,2)/2;rad=zeros(m,2);weights=zeros(m,n);err=0;
for j=1:m
    a=find(ok & ~any(Z(:,~Z(j,:)),2));assert(~isempty(a));
    [value,ix]=max(val(a));ix=a(ix);
    bound=max(d(ix,Z(j,:)))-value;
    assert(abs(bound-value)<1e-9)
    weights(j,:)=w(ix,:);rad(j,:)=sqrt(scale*max([value max(bound,value)],0));
    err=max(err,rad(j,2)-rad(j,1));
end
assert(err<1e-8*max(1,sqrt(scale))&&max(abs(sum(weights,2)-1))<1e-12)
end
