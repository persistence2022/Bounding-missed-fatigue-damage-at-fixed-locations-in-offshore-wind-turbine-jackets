function [G,B]=fj_support(S,ids,Q,tol)
if nargin<4,tol=2e-8;end
ids=ids(:);n=numel(ids);assert(n>0)
st=tic;S=S(ids,:);Q=Q(ids,:,:);
B=fj_bank(S);[Y,r,z]=fj_seedrows(S,Q);
opts=zeros(n,10);decision=cell(n,1);weights=decision;mixture=decision;
how=strings(n,1);assert(all(max(Y,[],1)>0),'A constant candidate needs separate handling')
for j=1:n
    other=[1:j-1,j+1:n];
    t=tic;d=fj_compare(j,other,B,Y,r,z,"classify",tol);
    d.opponents=ids(other);sig=d.q>0;
    if ~isempty(d.q),mixture{j}=[repmat(ids(j),sum(sig),1),ids(other(sig)),d.q(sig)];end
    weights{j}=[repmat(ids(j),size(d.weight,1),1),d.weight];
    opts(j,:)=[ids(j),d.status,d.L,d.U,d.cuts,d.knots,d.lp,nnz(sig),size(d.weight,1),toc(t)];
    decision{j}=d;how(j)=d.stop;
end
G=struct('ids',ids,'active',ids(opts(:,2)>=0),'strict',ids(opts(:,2)>0),'undecided',ids(opts(:,2)==0),...
    'summary',opts,'stop',how,'mix',vertcat(mixture{:}),'witness',vertcat(weights{:}),...
    'decision',{decision},'time',toc(st));
assert(~isempty(G.active))
end
