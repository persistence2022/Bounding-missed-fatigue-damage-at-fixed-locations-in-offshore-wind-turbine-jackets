function [q,n]=fj_shortcount(X,g,method,ids)
if nargin<4,ids=1:size(X,3)*g;end
if method==0,q=fj_direct(X,g,ids);n=size(X,1)*numel(ids);return,end
ids=ids(:);assert(all(ids>0&ids<=size(X,3)*g)&any(method==[1 2]))
q=zeros(numel(ids),10);a=(0:g-1)*360/g;V=[ones(1,g);cosd(a);sind(a)];
sections=ceil(ids/g);cols=mod(ids-1,g)+1;n=0;
for j=unique(sections)'
    ix=find(sections==j);
    for start=1:16:numel(ix)
        r=ix(start:min(numel(ix),start+15));Y=X(:,:,j)*V(:,cols(r));
        for u=1:numel(r)
            y=Y(:,u);
            if method==1
                y=fj_turns(y);
            else
                diffY=diff(y);up=diffY>0;
                if any(diffY==0)||numel(y)<3
                    y=fj_turns(y);
                else
                    v=y([true;up(1:end-1)~=up(2:end);true]);
                    if numel(v)==2,v=y([1 2 end]);end
                    y=v;
                end
            end
            q(r(u),:)=fj_range(y);n=n+numel(y);
        end
    end
end
end
