function fj_shared(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if isscalar(selector)&&selector=="",selector=["X","T_D","T_I","R_D","R_I","W_D","W_I"];end
if isscalar(selector)&&selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');selector=["pilot_D","pilot_I"];
end
for name=selector
    [S,Q,d,G]=fj_restore(c,name);ids=G.active(:);
    out=fullfile(d.dest,'shared');t=tic;
    fprintf('Shared knee and arbitrary exposure. %s, %d possible.\n',name,numel(ids))
    report=compute(S,Q,ids,c.margin,out);
    known=readmatrix(fullfile(d.dest,'scope','families.csv'),'NumHeaderLines',1);
    assert(isequal(report(:,1),known(:,1)))
    base=known(:,7)==1|known(:,3)==1;assert(all(report(base,2)>=0))
    fprintf('Shared knee %s. Strict %d, undecided %d. %.2f s.\n',name,nnz(report(:,2)>0),nnz(report(:,2)==0),toc(t))
    clear S Q G
end
end
function report=compute(S,Q,id,tol,out)
nr=size(S,2);n=length(id);bank=fj_bank(S(id,:));
assert(all(Q(id,1,:)>0,'all'))
A=reshape(Q(id,1,:),n,nr)';H=reshape(Q(id,2,:),n,nr)';
probes=[0 Inf 10^3.65 10^3.95];
status=[];allcover=[];weights=[];best=[];report=zeros(n,9);miss=[];
for j=1:n
    pos=id(j);ix=setdiff(1:n,j);allv=cellfun(@(a)a.z,bank(j,:),'UniformOutput',false);
    knots=unique(vertcat(allv{:}));
    Z=cell(nr,1);K=Z;
    for r=1:nr
        zz=bank{j,r}.z;v=fj_get(bank{j,r},zz);
        a=zeros(length(zz),length(ix));
        for i=1:numel(ix),a(:,i)=fj_get(bank{ix(i),r},zz)./v;end
        K{r}=zz;Z{r}=a;
    end
    state=0;rows=zeros(0,10);cover=zeros(0,8);lo=Inf;hi=Inf;eq=NaN;used=0;checked=0;
    samples=unique([probes,knots(end)*[.02 .1 .25 .5 .75]],'stable');
    todo=[0 Inf 0];terms=[];limit=2500;unresolved=[];
    while state~=1 && (~isempty(samples)||~isempty(todo)) && used<limit
        sample=~isempty(samples);
        if sample
            mid=samples(1);samples(1)=[];u=mid;v=mid;depth=-1;
        else
            u=todo(1,1);v=todo(1,2);depth=todo(1,3);todo(1,:)=[];
            a=knots(knots>u&knots<v);
            if ~isempty(a),mid=a(ceil(numel(a)/2));
            elseif isinf(v),mid=2*u;
            elseif u==0,mid=v/2;
            else,mid=sqrt(u*v);end
        end
        used=used+1;
        [D,den]=values(mid);point=D(:,ix)./den;
        if n==1
            l=0;h=0;p=ones(nr,1)/nr;
        else
            [~,l,p,h]=fj_game(point);
        end
        if h<hi,hi=h;eq=mid;end
        rows(end+1,:)=[pos used u v depth mid l h NaN 0];
        if h<1-tol
            state=1;mask=p>0;weight=p(mask)./den(mask);
            g=weight/sum(weight);idx=find(mask);
            terms=[repmat([pos mid],numel(g),1) idx p(mask) den(mask) weight g];
            all0=zeros(size(Q,1),1);
            for i=1:length(g)
                r=idx(i);
                if mid==0,y=Q(:,1,r);elseif isinf(mid),y=Q(:,2,r);
                else
                    y=zeros(size(Q,1),1);
                    for k=1:size(Q,1)
                        s=S{k,r};rr=s(:,1);
                        y(k)=sum(s(:,2).*rr.^3.*min(rr.^2,mid));
                    end
                end
                all0=all0+y*g(i);
            end
            den0=all0(pos);all0(pos)=0;[q0,k]=max(all0);rho=q0/den0;
            assert(rho<1-1e-9)
            best=[best;pos mid den0 k rho h];
            break
        end
        if sample,continue,end
        [U,f]=values(u);[V,g]=values(v);
        piv=[U(:,ix)./f;V(:,ix)./g;point];
        sel=cell(nr,1);
        for r=1:nr,sel{r}=Z{r}(K{r}>u&K{r}<v,:);end
        C=[piv;vertcat(sel{:})];[b,q]=prove(C,piv,tol);
        checked=checked+size(C,1);rows(end,9:10)=[b size(C,1)];
        if b>1+tol
            part=find(q>0);
            code=[pos used u v b size(C,1)];
            cover=[cover;repmat(code,numel(part),1),reshape(id(ix(part)),[],1),q(part)];
            lo=min(lo,b);continue
        end
        if mid<=u || mid>=v || depth>=45
            unresolved=[unresolved;u v depth];
        else
            todo=[todo;u mid depth+1;mid v depth+1];
        end
    end
    if state~=1
        unresolved=[unresolved;todo];
        if isempty(unresolved)
            state=-1;[~,ii]=unique(cover(:,2));L=sortrows(cover(ii,:),3);
            assert(L(1,3)==0 && isinf(L(end,4)) && all(L(1:end-1,4)==L(2:end,3)))
        else
            miss=[miss;repmat(pos,height(unresolved),1),unresolved];
        end
    end
    if state~=-1,lo=NaN;end
    report(j,:)=[pos state used eq hi lo length(unique(cover(:,2))) checked height(unresolved)];
    status=[status;rows];allcover=[allcover;cover];weights=[weights;terms];
    fprintf('Position %d, status %d, probes %d, lowest sampled ratio %.8g.\n',pos,state,used,hi)
end
fj_csv(out,'status',report,'position status probes best_z sampled_upper uniform_lower certified_intervals checked_rows unresolved_intervals')
fj_csv(out,'probes',status,'position probe interval_low interval_high depth squared_knee point_lower point_upper interval_lower checked_rows')
fj_csv(out,'certificates',allcover,'position probe interval_low interval_high interval_lower checked_rows opponent fraction')
fj_csv(out,'weights',weights,'position squared_knee slot p value coefficient weight')
fj_csv(out,'winners',best,'position squared_knee score runner checked_ratio ratio_among_active')
fj_csv(out,'unknown',miss,'position lower_z upper_z depth')
    function [D0,d0]=values(z)
        if z==0,D0=A;
        elseif isinf(z),D0=H;
        else
            D0=zeros(nr,n);
            for r0=1:nr
                for i0=1:n,D0(r0,i0)=fj_get(bank{i0,r0},z);end
            end
        end
        d0=D0(:,j);
    end
end
function [l,q]=prove(R,P,tol)
k=size(P,2);[l,b]=max(min(R,[],1));q=zeros(k,1);q(b)=1;
if l>1+tol || k==1,return,end
for it=1:80
    [x,~,~,u]=fj_game(P);[v,h]=min(R*x);
    if v>l,l=v;q=x;end
    if l>1+tol || u<1+tol || u-l<1e-10,return,end
    P=[P;R(h,:)];
end
end
