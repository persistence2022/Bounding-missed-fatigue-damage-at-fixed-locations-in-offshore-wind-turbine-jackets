function A=fj_angular(X,w,S,Q,root,local,cap,tol)
if nargin<8,tol=5e-4;end
if nargin<7,cap=1024;end
if nargin<6,local=[];end
if ~isfolder(root),mkdir(root);end
nm=size(X{1},3);nr=numel(X);g0=size(S,1)/nm;
assert(g0>=16 && mod(g0,8)==0 && numel(w)==nr)
values=sum(Q(:,3:5,:).*reshape(w,1,1,[]),3);
best=max(values,[],1);target=best;stats=[];endpoints=zeros(nm*3,7);
Z=cell(nm,1);records=zeros(nm,6);audit=0;queries=0;
for j=1:nm
    ix=(j-1)*g0+(1:g0);g=g0;V=S(ix,:);Y=values(ix,:);
    [old,~]=fj_sector(V(1:2:end,:),w);
    err=max(Y(2:2:end,:)./max(old,realmin),[],1);
    assert(max(err)<1+1e-8)
    audit=audit+numel(old);extras=0;t=tic;Z{j}=cell(1,1);
    while true
        [U,k,C]=fj_sector(V,w);assert(all(abs(Y-k)<=1e-8*max(Y,realmin),'all'))
        [lo,p]=max(Y,[],1);hi=max(U,[],1);theta=(p-1)*360/g;
        best=max(best,lo);
        gap=hi./max(lo,realmin)-1;
        for e=1:3
            stats(end+1,:)=[j g e lo(e) hi(e) gap(e) theta(e) sum(U(:,e)>=lo(e)) extras];
        end
        Z{j}{1+round(log2(g/g0))}=...
            [repmat([j g],g,1) (0:g-1)'*360/g Y U C];
        recheck=any(hi>best*(1+tol)) || (ismember(j,local)&&any(gap>tol));
        if ~recheck || g>=cap,break,end
        W=cell(2*g,nr);W(1:2:end,:)=V;v=zeros(g,3);
        for r=1:nr
            mid=(j-1)*2*g+(2:2:2*g);
            [m,b]=fj_direct(X{r},2*g,mid);W(2:2:end,r)=b(:);
            v=v+w(r)*m(:,3:5);
        end
        test=max(v./max(U,realmin),[],1);assert(max(test)<1+1e-8)
        err=max(err,test);audit=audit+numel(v);
        tmp=zeros(2*g,3);tmp(1:2:end,:)=Y;tmp(2:2:end,:)=v;Y=tmp;
        V=W;queries=queries+g*nr;extras=extras+g*nr;g=g*2;
    end
    endpoints((j-1)*3+(1:3),:)=[repmat(j,3,1),(1:3)',lo',hi',theta',gap',repmat(g,3,1)];
    Z{j}=vertcat(Z{j}{:});records(j,:)=[j err extras toc(t)];
end
grid=vertcat(Z{:});aggr=zeros(3,8);possible=[];
for e=1:3
    y=endpoints(e:3:end,:);[lb,j]=max(y(:,3));[ub,h]=max(y(:,4));
    mask=y(:,4)>=lb;aggr(e,:)=[e j lb ub ub/lb-1 h y(j,5) nnz(mask)];
    for q=find(mask)'
        rows=grid(grid(:,1)==q & grid(:,2)==y(q,7),:);ix=rows(:,6+e)>=lb;
        possible=[possible;[repmat([e q y(q,7)],nnz(ix),1) rows(ix,3) rows(ix,3)+360/y(q,7) rows(ix,6+e)]];
    end
end
write(stats,'layers','section grid law lower upper relative_gap angle_deg possible_arcs additional_queries')
write(grid,'arcs','section grid left_deg air cp free upper_air upper_cp upper_free M3 M5 air_moment air_positive air_corrected cp_moment cp_positive cp_corrected')
write(records,'trials','section maximum_ratio_air maximum_ratio_cp maximum_ratio_free new_queries elapsed_s')
write(endpoints,'sections','section law lower upper angle_deg relative_gap grid')
write(aggr,'ring','law section lower upper relative_gap upper_section best_angle_deg possible_sections')
write(possible,'candidate_arcs','law section grid left_deg right_deg upper')
A=struct('full',aggr,'site',endpoints,'gridPeak',target,'midpoints',audit,'ratio',max(records(:,2:4),[],'all'),...
    'queries',queries,'tolerance',tol,'cap',cap,'passing',all(aggr(:,5)<=tol));
    function write(v,name,head)
        fj_csv(root,name,v,head)
    end
end
