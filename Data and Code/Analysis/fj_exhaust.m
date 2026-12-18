function [Q,times,book]=fj_exhaust(X,g)
nr=numel(X);N=g*size(X{1},3);Q=zeros(N,10,nr);times=zeros(nr,1);
if nargout==3,book=cell(N,nr);end
for r=1:nr
    st=tic;
    if nargout<3,Q(:,:,r)=fj_direct(X{r},g);
    else,[Q(:,:,r),s]=fj_direct(X{r},g);book(:,r)=s(:);end
    times(r)=toc(st);
end
end
