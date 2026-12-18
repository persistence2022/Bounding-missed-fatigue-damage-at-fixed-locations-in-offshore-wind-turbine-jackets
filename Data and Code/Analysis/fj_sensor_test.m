function R=fj_sensor_test(X,g,tol,out)
n=g/2;assert(mod(g,8)==0)
nr=numel(X);theta=(0:n-1)'*360/g;V=[cosd(theta),sind(theta)];
anchor=[1 1+g/4];ids=(1:n)';S=cell(n,nr);Q=nan(n,2,nr);
B=zeros(n,2,nr);F=zeros(nr,2,n);t0=tic;
for r=1:nr
    x=X{r};assert(size(x,2)==2&&all(isfinite(x),'all'))
    for h=1:2
        j=anchor(h);[Q(j,:,r),S{j,r}]=monomial(x(:,h));
    end
    for k=1:2
        p=2*k+1;
        B(:,k,r)=(abs(V)*Q(anchor,k,r).^(1/p)).^p*(1+2e-11);
    end
    B(anchor,:,r)=Q(anchor,:,r);
    assert(all(B(:,:,r)>0,'all'))
    z=B(:,2,r)./B(:,1,r);
    for h=1:2,F(r,h,:)=fj_kernel(S{anchor(h),r},z)./B(:,2,r);end
end
single=false(n,1);mixed=single;shape=single;L=zeros(n,1);q=zeros(2,n);
for j=1:n
    [q(:,j),L(j),v,mixed(j)]=fj_cover(F(:,:,j),true,tol);single(j)=v>1+tol;
end
extra=setdiff(find(~mixed),anchor);data=cell(n,nr);U=cell(n,nr);
for r=1:nr
    C=fj_prefix(S([anchor anchor],r));
    for j=extra'
        [W,H,b]=fj_rank(C,theta(j),B(j,:,r),8);
        [x,y]=fj_hull(W,H,b);U{j,r}=[x y];
        data{j,r}=[fj_kernel(S{anchor(1),r},x),fj_kernel(S{anchor(2),r},x)]./y;
    end
end
for j=extra'
    A=vertcat(data{j,:});
    [mix,v,~,pass]=fj_cover(A,true,tol);
    if pass,shape(j)=true;q(:,j)=mix;L(j)=v;end
end
active=~(mixed|shape);ask=active;ask(anchor)=true;
for r=1:nr
    for j=extra'
        if active(j),[Q(j,:,r),S{j,r}]=monomial(X{r}*V(j,:)');end
    end
end
queries=[nnz(~single | ismember(ids,anchor)),nnz(~mixed | ismember(ids,anchor)),nnz(ask)]*nr;
ts=toc(t0);
flat=active & all(Q(:,1,:)==0,3);
keep=find(active & ~flat);assert(~isempty(keep))
st=tic;G=classify(S,Q,keep,tol);t1=toc(st);
ev=tic;Z=zeros(g,2,nr);book=cell(n,nr);raw=zeros(g*nr,6);ratio=zeros(1,5);bad=0;knots=0;
D=[V;-V];assert(max(abs(D-[cosd((0:g-1)'*360/g),sind((0:g-1)'*360/g)]),[],'all')<1e-13)
for r=1:nr
    x=X{r};
    for j=1:g
        [u,s]=monomial(x*D(j,:)');
        Z(j,:,r)=u;
        if j<=n
            book{j,r}=s;
        else
            a=book{j-n,r};
            assert(isequal(a,s))
        end
        raw((r-1)*g+j,:)=[r j mod(j-1,n)+1 360*(j-1)/g u];
    end
    ref=Z(1:n,:,r);score=max(ref,[],1);
    assert(isequal(ref,Z(n+1:g,:,r))&&all(score>0))
    ratio(1:2)=max(ratio(1:2),max(ref./B(:,:,r),[],1));
    ratio(3)=max(ratio(3),max(abs(Q(ask,:,r)-ref(ask,:))./max(score,realmin),[],'all'));
    bad=bad+nnz(~active & any(ref>=score*(1-1e-10),2));
    C=fj_prefix(book([anchor anchor],r));
    for j=extra'
        s=book{j,r};if isempty(s),continue,end
        [~,~,~,h]=fj_rank(C,theta(j),B(j,:,r),8);
        v=sort(repelem(s(:,1),2*s(:,2)),'descend');top=cumsum(h);
        top(end+1:max(end,numel(v)))=top(end);
        ratio(4)=max(ratio(4),max(cumsum(v)./top(1:length(v))));
        b=U{j,r};z=unique([s(:,1).^2;b(:,1)]);
        ratio(5)=max(ratio(5),max(fj_kernel(s,z)./fj_value(b,z)));
    end
    for j=find(~active)'
        s=book{j,r};z=s(:,1).^2;
        if isempty(z),continue,end
        u=fj_kernel(s,z);
        a=q(1,j)*fj_kernel(book{anchor(1),r},z)+q(2,j)*fj_kernel(book{anchor(2),r},z);
        assert(min(a./u)>1+tol-1e-8)
        knots=knots+numel(z);
    end
end
assert(bad==0 && max(ratio)<1+1e-8 && ratio(3)<1e-7)
audit=fj_packed(G,book,true);tv=toc(ev);
summed=sum(Z(1:n,:,:),3)/nr;
sub=(1:g/8:n)';info=zeros(2,9);individual=zeros(2*nr,8);
for k=1:2
    y=summed(:,k);[m,i]=max(y);[l,j]=max(y(sub));[u,v]=max(y(G.active));
    assert(abs(u/m-1)<1e-7)
    assert(all(ismember(find(y>=m*(1-1e-10)),G.active)))
    info(k,:)=[2*k+1 i theta(i) m sub(j) theta(sub(j)) 1-l/m G.active(v) length(G.active)];
    for r=1:nr
        a=Z(1:n,k,r);[m,i]=max(a);[l,j]=max(a(sub));
        assert(all(ismember(find(a>=m*(1-1e-10)),G.active)))
        individual((k-1)*nr+r,:)=[r 2*k+1 i theta(i) m sub(j) theta(sub(j)) 1-l/m];
    end
end
[best,wt,mix]=retention(book,Z(1:n,:,:),G.active,sub,tol);
Y=struct('records',nr,'directions',g,'classes',n,'calls',queries,'complete',n*nr,'full',g*nr,...
    'remaining',numel(keep),'eligible',G.active,'strict',G.strict,'unresolved',G.undecided,'flat',find(flat),...
    'audit',ratio,'checked_initial',knots,'checked_membership',sum(audit(:,9)),...
    'wrong',bad,'performance',[ts t1 tv],'equal',info,'coarse',best);
fj_csv(out,'full',raw,'slot position class angle_deg M3 M5')
fj_csv(out,'projection',info,'exponent class angle_deg fixed coarse_class coarse_angle_deg loss eligible_best count')
fj_csv(out,'by_block',individual,'slot exponent class angle_deg fixed coarse_class coarse_angle_deg loss')
fj_csv(out,'screen',[(1:n)' theta ask single mixed shape L q' flat],'class angle_deg called single mixed refined factor first second flat')
fj_csv(out,'membership',audit,'class status lower upper verified_floor verified_upper worst winner checked_knots')
fj_csv(out,'dual',G.mix,'class opponent fraction')
fj_csv(out,'weights',G.witness,'class slot squared_knee p value coefficient')
fj_csv(out,'grid_weights',wt,'target slot squared_knee p normalization coefficient')
fj_csv(out,'grid_dual',mix,'target opponent fraction')
fj_json(fullfile(out,'scope.json'),Y)
R=struct('meta',Y,'raw',raw,'fixed',info,'block',individual);
end
function [u,s]=monomial(y)
if max(y)==min(y)
    u=[0 0];s=zeros(0,2);return
end
v=rainflow(y);s=v(v(:,2)>0,[2 1]);
u=s(:,2)'*(s(:,1).^[3 5]);
end
function [B,Y,r,z]=seed(S,Q,ids)
n=length(ids);nr=size(S,2);r=repmat((1:nr)',2,1);z=repelem([0;Inf],nr);
Y=[reshape(Q(ids,1,:),n,nr)';reshape(Q(ids,2,:),n,nr)'];
B=fj_bank(S(ids,:));
end
function G=classify(S,Q,ids,tol)
ids=ids(:);n=length(ids);
[B,Y,r,z]=seed(S,Q,ids);
all=cell(n,1);mix=all;w=all;state=zeros(n,1);
for j=1:n
    ix=setdiff(1:n,j);d=fj_compare(j,ix,B,Y,r,z,"classify",tol);d.opponents=ids(ix);state(j)=d.status;
    w{j}=[repmat(ids(j),size(d.weight,1),1),d.weight];all{j}=d;
    k=find(d.q>0);
    if ~isempty(k),mix{j}=[repmat(ids(j),length(k),1),reshape(d.opponents(k),[],1),d.q(k)];end
end
G=struct('ids',ids,'active',ids(state>=0),'strict',ids(state>0),'undecided',ids(state==0),'decision',{all},...
    'witness',vertcat(w{:}),'mix',vertcat(mix{:}));
assert(~isempty(G.active))
end
function [bound,weights,mix]=retention(S,Q,ids,subset,tol)
extra=setdiff(ids,subset);a=[subset;extra(:)];n=length(subset);
[B,Y,r,z]=seed(S,Q,a);lo=1;hi=1;key=0;weights=[];mix=[];
for j=1:numel(extra)
    d=fj_compare(n+j,1:n,B,Y,r,z,"value",tol);
    k=find(d.q>0);
    if d.U<hi,key=a(n+j);end
    lo=min(lo,d.L);hi=min(hi,d.U);
    weights=[weights;repmat(a(n+j),size(d.weight,1),1) d.weight];
    mix=[mix;repmat(a(n+j),length(k),1) subset(k) d.q(k)];
end
bound=[lo hi key];assert(hi-lo<1e-7)
end
