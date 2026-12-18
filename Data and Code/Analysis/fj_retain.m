function R=fj_retain(S,Q,active,retained,tol)
if nargin<5,tol=2e-8;end
retained=unique(retained(:));assert(~isempty(retained))
miss=setdiff(active,retained);ind=[retained;miss];n=numel(retained);
B=fj_bank(S(ind,:));[Y,r,z]=fj_seedrows(S(ind,:),Q(ind,:,:));
st=tic;Z=zeros(length(miss),5);w=cell(length(miss),1);op=w;
for j=1:numel(miss)
    d=fj_compare(n+j,1:n,B,Y,r,z,"value",tol);
    Z(j,:)=[miss(j) d.L d.U d.lp d.knots];
    w{j}=[repmat(miss(j),size(d.weight,1),1),d.weight];
    ix=d.q>0;op{j}=[repmat(miss(j),nnz(ix),1),retained(ix),d.q(ix)];
end
[hi,l]=min([1;Z(:,3)]);lo=min([1;Z(:,2)]);key=0;
if l>1,key=Z(l-1,1);end
R=struct('target',key,'L',lo,'U',hi,'all',Z,'weights',vertcat(w{:}),'mix',vertcat(op{:}),'time',toc(st));
end
