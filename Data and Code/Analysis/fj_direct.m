function [Q,book]=fj_direct(X,g,ids)
if nargin<3,ids=1:size(X,3)*g;end
assert(all(ids>=1) && all(ids<=size(X,3)*g))
Q=zeros(numel(ids),10);details=nargout>1;
if details,book=cell(numel(ids),1);end
angles=(0:g-1)*360/g;V=[ones(1,g);cosd(angles);sind(angles)];
sec=ceil(ids/g);col=mod(ids-1,g)+1;
for j=unique(sec(:))'
    ix=find(sec==j);
    for u=1:16:numel(ix)
        batch=ix(u:min(u+15,numel(ix)));
        data=X(:,:,j)*V(:,col(batch));
        for t=1:numel(batch)
            ii=batch(t);
            if details,[Q(ii,:),book{ii}]=fj_range(data(:,t));
            else,Q(ii,:)=fj_range(data(:,t));end
        end
    end
end
end
