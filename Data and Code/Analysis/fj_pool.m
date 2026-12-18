function [pool,corners,annual]=fj_pool(Q,w,ids)
assert(all(w>0) && numel(w)==size(Q,3))
V=Q(ids,1:4,:);assert(all(isfinite(V),'all'))
annual=sum(V.*reshape(w,1,1,[]),3);
[~,ix]=max(cat(3,V,annual),[],1);
corners=reshape(ids(ix(:)),4,[]);
pool=unique(corners(:));
end
