function P=fj_screen(X,w,g,rule,tol)
if nargin<5,tol=2e-8;end
rule=string(rule);assert(any(rule==["single","mixed","shape"]))
tall=tic;nr=numel(X);N=size(X{1},3)*g;nsec=N/g;
assert(all(w>0) && length(w)==nr && mod(g,4)==0)
ids=(1:g/4:N)';isanchor=false(N,1);isanchor(ids)=true;
Q=nan(N,10,nr);B=zeros(N,2,nr);S=cell(N,nr);
for r=1:nr
    assert(size(X{r},3)==nsec && size(X{r},2)==3)
    [B(:,:,r),Q(ids,:,r),k,a]=fj_arc(X{r},g,4);
    assert(isequal(a(:),ids));S(ids,r)=k(:);
end
tA=toc(tall);tc=tic;
[C,corners]=fj_pool(Q,w,ids);nc=numel(C);
A=zeros(nr,nc,N);valid=false(nr,N);
for r=1:nr
    u=B(:,1,r);v=B(:,2,r);yes=(u>0 & v>0);valid(r,:)=yes;
    z=v(yes)./u(yes);
    for i=1:nc
        A(r,i,yes)=fj_kernel(S{C(i),r},z)./v(yes);
    end
end
mix=zeros(nc,N);L=zeros(N,1);lOne=L;coarse=false(N,1);nsol=0;
for j=1:N
    if ~any(valid(:,j))
        L(j)=Inf;lOne(j)=Inf;coarse(j)=true;continue
    end
    [mix(:,j),L(j),lOne(j),coarse(j),sol]=fj_cover(A(valid(:,j),:,j),rule~="single",tol);
    nsol=nsol+sol;
end
clear A
assert(~any(coarse(C))||all(B(C,:,:)==0,'all'))
tC=toc(tc);ts=tic;
extra=find(~coarse & ~isanchor);
L2=nan(N,1);rank3=L2;rank5=L2;used=zeros(N,1);nsol2=0;
coeff=zeros(nc,N);shape=false(N,1);knots=cell(numel(extra),nr);
if rule=="shape" && ~isempty(extra)
    pay=cell(nr,1);rat=zeros(numel(extra),2,nr);
    for r=1:nr
        old=0;ix=cell(length(extra),1);zv=ix;yv=ix;
        for h=1:numel(extra)
            j=extra(h);sec=ceil(j/g);
            if sec~=old
                a=fj_prefix(S(ids(4*(sec-1)+(1:4)),r));old=sec;
            end
            [W,H,bc]=fj_rank(a,mod(j-1,g)*360/g,B(j,:,r),8);
            [xx,yy]=fj_hull(W,H,bc);
            knots{h,r}=[xx,yy];
            rat(h,:,r)=bc./max(B(j,:,r),realmin);
            ix{h}=repmat(h,numel(xx),1);zv{h}=xx(:);yv{h}=yy(:);
        end
        jj=vertcat(ix{:});z=vertcat(zv{:});v=vertcat(yv{:});
        values=zeros(numel(z),nc);
        for i=1:nc,values(:,i)=fj_kernel(S{C(i),r},z)./v;end
        nn=accumarray(jj,1,[numel(extra),1]);pay{r}=mat2cell(values,nn,nc);
    end
    pay=horzcat(pay{:});
    rank3(extra)=mean(rat(:,1,:),3);rank5(extra)=mean(rat(:,2,:),3);
    for h=1:numel(extra)
        j=extra(h);A=vertcat(pay{h,:});used(j)=size(A,1);
        if isempty(A),shape(j)=true;L2(j)=Inf;continue,end
        [coeff(:,j),L2(j),~,shape(j),sol]=fj_cover(A,true,tol);nsol2=nsol2+sol;
    end
end
tR=toc(ts);tq=tic;
drop=coarse|shape;todo=find(~drop & ~isanchor);
for r=1:nr
    [Q(todo,:,r),b]=fj_direct(X{r},g,todo);S(todo,r)=b(:);
end
tE=toc(tq);T=toc(tall);
called=isanchor|~drop;sites=find(~drop);
if isempty(sites)
    assert(all(B==0,'all'))
    drop(:)=false;sites=(1:N)';called(:)=true;
    for r=1:nr,[Q(:,:,r),s]=fj_direct(X{r},g);S(:,r)=s(:);end
end
annual=sum(Q.*reshape(w,1,1,[]),3);
[maximum,where]=max(annual(sites,1:5),[],1);loc=sites(where);
P=struct('rule',rule,'g',g,'w',w(:),'tol',tol,'ids',ids,'called',called,'sites',sites,...
    'Q',Q,'B',B,'S',{S},'C',C,'corners',corners,'single',lOne,'L',L,'q',mix,'coarse',coarse,...
    'L2',L2,'q2',coeff,'shape',shape,'extra',extra,'knots',{knots},'nknots',used,...
    'rank3',rank3,'rank5',rank5,'peak',maximum,'locations',loc(:)','nLP',[nsol nsol2],...
    'time',[tA tC tR tE T],'queries',nnz(called)*nr,'full',N*nr);
assert(sum(called)==numel(ids)+numel(todo) || all(B==0,'all'))
end
