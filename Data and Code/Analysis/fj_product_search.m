function T=fj_product_search(B,pos,tol,control)
if nargin<4,control=[1600 100 1200];end
[n,m]=size(B);assert(n>1 && m>=1)
ix=1:n-1;f3=cellfun(@(t)t.m3,B(n,:))';f5=cellfun(@(t)t.m5,B(n,:))';
sc=1./sqrt(f3.*f5);s0=median(f5./f3);assert(all(sc>0 & isfinite(sc)))
Z=unique([0;s0*logspace(-2,1.5,20)';10^3.65;10^3.95;Inf]);
Y=allrecords(Z);base=reshape(Y,[],m);
U=diag(sc);trial=cell(m,1);full=cell(m,1);knots=cell(m,1);
for j=1:m
    y=Y(:,:,j);
    trial{j}=[y(:,ix)./y(:,n),Z,y(:,n)*sc(j)];
end
todo=[0 0 1:m];tree=zeros(0,12);weights=zeros(0,4);status=0;steps=0;
wit=[];mix=[];lower=Inf;total=0;upper=Inf;memory=0;iterations=0;
while ~isempty(todo) && steps<control(1)
    parent=todo(end,1);side=todo(end,2);cellID=todo(end,3:end);todo(end,:)=[];
    A=vertcat(trial{cellID});
    R=repelem(cellID(:),cellfun(@(t)size(t,1),trial(cellID(:))));
    checked=0;lo=0;flag=0;cut=[0 0 0];steps=steps+1;
    for loop=1:control(2)
        [q,~,p,hi]=fj_game(A(:,ix));iterations=iterations+1;
        if hi<1-tol
            ii=find(p>0);r=R(ii);zz=A(ii,n);mass=p(ii);
            lambda=mass./A(ii,n+1);[zk,~,g]=unique(zz);l=accumarray(g,lambda);
            E=allrecords(zk);W=reshape(E,[],m);
            e=U(:,r)*mass;
            for swap=1:2
                L=reshape(l'*reshape(E,numel(l),[]),n,m)';
                [~,~,w,u]=fj_game(L(:,ix)./L(:,n));upper=min(upper,u);
                if u<1-tol
                    flag=1;e=w./L(:,n);break
                end
                d=reshape([base*e;W*e],[],1);
                d=[reshape(d(1:numel(Z)*n),[],n);reshape(d(numel(Z)*n+1:end),[],n)];
                [~,~,w2,u2]=fj_game(d(:,ix)./d(:,n));upper=min(upper,u2);
                if u2<1-tol
                    flag=1;x=[Z;zk];[zk,~,g]=unique(x);
                    l=accumarray(g,w2./d(:,n));break
                end
                e=w./L(:,n);
                if swap==1
                    D=reshape(W*e,[],n);[~,~,tt]=fj_game(D(:,ix)./D(:,n));
                    l=tt./D(:,n);
                end
            end
            if flag==1
                e=e/sum(e);l=l/sum(l);
                wit=[find(e>0),e(e>0)];mix=[zk(l>0),l(l>0)];
                status=1;break
            end
            zc=zz;zc(zz==0)=s0*1e-6;zc(isinf(zz))=s0*1e6;
            L=log(zc);priority=mass.*mass'.*abs(L-L').*(r~=r');
            for a=1:numel(ii)
                for b=a+1:numel(ii)
                    dist=norm((U(:,r(a))-U(:,r(b)))./sc,1);
                    priority(a,b)=priority(a,b)*dist*max(abs(A(ii(a),ix)-A(ii(b),ix)));
                end
            end
            priority=triu(priority,1);[val,id]=max(priority(:));
            if val==0,break,end
            [a,b]=ind2sub(size(priority),id);
            i=r(a);j=r(b);left=find(cellID==i);right=find(cellID==j);
            k=size(U,2)+1;U(:,k)=(U(:,i)+U(:,j))/2;
            if all(U(:,k)==U(:,i))||all(U(:,k)==U(:,j)),break,end
            C=reshape(base*U(:,k),[],n);
            trial{k}=[C(:,ix)./C(:,n) Z C(:,n)];
            full{k}=[];knots{k}=[];
            cut=[left right k];other=cellID;other(right)=k;curr=cellID;curr(left)=k;
            todo=[todo;steps 2 other;steps 1 curr];
            flag=2;break
        end
        lo=Inf;added=[];hit=find(q>0);
        for k=cellID
            if isempty(full{k})
                rr=find(U(:,k)>0);
                knots{k}=unique(vertcat_z(B(n,rr)));
                if memory+8*(n+1)*numel(knots{k})>control(3)*1024^2
                    full=cell(size(full));memory=0;
                end
                D=zeros(numel(knots{k}),n);
                for a=reshape(rr,1,[])
                    for b=1:n
                        D(:,b)=D(:,b)+U(a,k)*fj_get(B{b,a},knots{k});
                    end
                end
                full{k}=[D(:,ix)./D(:,n) D(:,n)];
                memory=memory+8*numel(full{k});
            end
            sub=full{k};[v,h]=min(sub(:,hit)*q(hit));
            checked=checked+numel(knots{k});lo=min(lo,v);
            if v<=1+tol && ~ismember(knots{k}(h),trial{k}(:,n))
                row=[sub(h,ix) knots{k}(h) sub(h,n)];
                trial{k}=[trial{k};row];added=[added;k row];
            end
        end
        if lo>1+tol
            weights=[weights;repmat([pos steps],numel(hit),1) hit q(hit)];
            flag=-1;lower=min(lower,lo);break
        end
        if isempty(added),break,end
        A=[A;added(:,2:end)];R=[R;added(:,1)];
    end
    total=total+checked;
    tree=[tree;pos steps parent side cut flag lo hi checked loop];
    if flag==1 || flag==0,break,end
end
if isempty(todo) && flag==-1,status=-1;else,lower=NaN;end
if ~isfinite(upper),upper=NaN;end
T=struct('summary',[status steps sum(tree(:,8)==-1) lower upper total size(todo,1) iterations],...
    'scale',sc,'tree',tree,'weights',weights,'exposure',wit,'law',mix);
    function Y0=allrecords(xv)
        Y0=zeros(numel(xv),n,m);ok=xv>0 & isfinite(xv);
        for r0=1:m
            for h0=1:n
                f=B{h0,r0};y0=zeros(size(xv));y0(xv==0)=f.m3;y0(isinf(xv))=f.m5;
                y0(ok)=fj_get(f,xv(ok));Y0(:,h0,r0)=y0;
            end
        end
    end
end
function z=vertcat_z(row)
x=cellfun(@(t)t.z,row,'UniformOutput',false);z=vertcat(x{:});
end
