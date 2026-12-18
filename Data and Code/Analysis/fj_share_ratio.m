function [lo,hi,choice,g]=fj_share_ratio(B,T)
m=size(B,2);n=max(size(B,1),size(T,1));ng=m/3;
assert(m==size(T,2)&&ng==round(ng)&&all(isfinite(B),'all')&&all(T>0,'all')&&all(isfinite(T),'all'))
if size(B,1)==1,B=repmat(B,n,1);end
if size(T,1)==1,T=repmat(T,n,1);end
assert(size(B,1)==n&&size(T,1)==n)
hi=sum(B,2)./sum(T,2);
denmin=sum(min(reshape(T,n,3,ng),[],2),3);
base=(1:n)'+3*n*(0:ng-1);
for j=1:32
    [z,ix]=min(reshape(B-hi.*T,n,3,ng),[],2);
    idx=base+n*(reshape(ix,n,ng)-1);
    vertex=sum(B(idx),2)./sum(T(idx),2);
    if n==1
        vertex=sum(B(idx),'all')/sum(T(idx),'all');
    elseif size(idx,2)==1,vertex=reshape(B(idx),[],1)./reshape(T(idx),[],1);
    end
    g=sum(z,3);
    lo=hi+min(0,g)./denmin;
    if all(abs(vertex-lo)<2e-11.*max(1,abs(vertex))),break,end
    hi=vertex;
end
assert(all(abs(vertex-lo)<1e-8.*max(1,abs(vertex))))
choice=reshape(ix,n,ng);
pad=2e-10*max(1,abs(vertex));
lo=min(lo,vertex)-pad;hi=vertex+pad;
end
