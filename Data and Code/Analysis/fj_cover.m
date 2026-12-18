function [q,L,single,success,solved]=fj_cover(A,allow,tol)
assert(~isempty(A) && min(A,[],'all')>=0 && all(isfinite(A),'all'))
[single,h]=max(min(A,[],1));q=zeros(size(A,2),1);q(h)=1;L=single;
solved=false;
if allow && L<=1+tol && size(A,2)>1 && all(max(A,[],2)>1+tol)
    [trial,~,~,~]=fj_game(min(A,1e5));
    solved=true;
    if min(A*trial)>L,q=trial;L=min(A*q);end
end
success=L>1+tol;
end
