function [scores,state,pair]=fj_exchange_rule(Y,id)
assert(size(Y,2)==11&&numel(id)==size(Y,1))
[mx,idx]=max(Y,[],1);assert(all(mx>0)&all(Y>=0,'all'))
C=Y./mx;id=id(:);first=idx(1);
state=[(0:10)' id(idx(:)) mx' C(first,:)'];
E=nchoosek(1:5,2);scores=zeros(32,8);pair=zeros(10,4);
for k=1:10
    [v,j]=max(min(C(:,[1,k+1]),[],2));
    pair(k,:)=[k id(j) v C(first,k+1)];
end
for k=0:31
    b=logical(bitget(k,1:5));s=[1;1+find(~any(b(E),2))];
    [v,j]=max(min(C(:,s),[],2));[u,j0]=min(C(first,s));[w,i]=min(C(j,s));
    assert(abs(w-v)<1e-12 && v>=u-1e-14)
    scores(k+1,:)=[k sum(b) numel(s) id(j) v s(i)-1 u s(j0)-1];
end
assert(abs(scores(end,5)-1)<1e-12)
for k=0:31
    sup=bitand(0:31,k)==k;
    assert(min(scores(sup,5))>=scores(k+1,5)-1e-12)
end
end
