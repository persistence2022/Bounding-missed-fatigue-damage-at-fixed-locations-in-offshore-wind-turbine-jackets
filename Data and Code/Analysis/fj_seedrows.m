function [Y,rv,zv]=fj_seedrows(S,Q)
[n,nr]=size(S);Y=zeros(4*nr,n);
zv=repelem([0;Inf;10^(16.13-12.48);10^(16.13-12.18)],nr);
rv=repmat((1:nr)',4,1);
if nargin>=2 && ~isempty(Q)
    assert(size(Q,1)==n && size(Q,3)==nr)
    for k=1:4
        u=reshape(Q(:,k,:),n,nr)';
        if k>=3,u=u*10^16.13;end
        Y((1:nr)+(k-1)*nr,:)=u;
    end
else
    for r=1:nr
        ix=r:nr:4*nr;
        for j=1:n,Y(ix,j)=fj_law(S{j,r},zv(ix));end
    end
end
end
