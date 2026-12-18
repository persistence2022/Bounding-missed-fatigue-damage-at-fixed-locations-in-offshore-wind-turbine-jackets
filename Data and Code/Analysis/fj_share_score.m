function [score,hit]=fj_share_score(B,T)
n=size(B,1);k=size(T,1);score=inf(n,1);hit=zeros(n,1);
[~,order]=sort(sum(T,2),'descend');
for i=1:max(1,floor(8000/n)):k
    j=order(i:min(k,i+max(1,floor(8000/n))-1));
    tmp=fj_share_ratio(repmat(B,numel(j),1),repelem(T(j,:),n,1));
    [val,loc]=min(reshape(tmp,n,[]),[],2);
    yes=val<score;score(yes)=val(yes);hit(yes)=j(loc(yes));
end
assert(all(hit>=1))
end
