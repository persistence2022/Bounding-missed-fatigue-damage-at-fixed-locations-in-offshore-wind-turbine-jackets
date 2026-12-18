function fj_conditional(c,selector)
if nargin<2,selector="";end
if selector=="test"
    root=fullfile(c.record,'analytic','conditional');
    S=solve([1 1;.5 .7],[1 .6;.6 1],[1;1],[.5;.5],1,1);
    assert(size(S.bands,1)==2 && max(abs(S.bands(:,3:4)-[0 0;.3 .4]),[],'all')<1e-9)
    write(root,S);fprintf('Conditional two-site loss set verified.\n');return
end
assert(isscalar(selector) && any(selector==["","demo"]));pilot=selector=="demo";
if pilot,c.out=fullfile(c.record,'pilot');label="pilot";else,label="T";end
paths=["D","I"];M=cell(1,2);d=cell(1,2);
for i=1:2
    d{i}=fj_cases(c,label+"_"+paths(i));
    f=load(fullfile(d{i}.dest,'reference.mat'),'Q','t');z=fj_key(c,d{i});
    assert(isequal(f.t.counts,z.counts));M{i}=f.Q(:,3:5,:);
end
g=d{1}.g;w=d{1}.w/sum(d{1}.w);[~,~,grp]=unique(d{1}.jobs.group);
assert(isequal(d{1}.jobs.group,d{2}.jobs.group)&&isequal(d{1}.w,d{2}.w))
for s=1:2
    ref=d{s}.name;choice=d{3-s}.name;root=fullfile(c.out,'pairs',ref+"_from_"+choice);
    target=fullfile(root,'conditional');Z=[];cuts=[];counts=[];timer=tic;
    if ~pilot
        boot=read0(root,'bootstrap');omit=read0(root,'deletion');
        src=fullfile(d{3-s}.dest,'exposure');
        radius=read0(src,'radii');mass=read0(src,'exposures');map=read0(src,'mapping');
        map=map(map(:,1)==2,:);assert(all(map(:,2)==map(:,3))&&all(map(:,4)==1))
    end
    for e=1:3
        D=squeeze(M{s}(:,e,:));P=squeeze(M{3-s}(:,e,:));
        result=solve(D,P,grp,w,g,e);
        if isempty(Z),Z=result;else
            list=fieldnames(Z);
            for h=1:numel(list),j=list{h};Z.(j)=[Z.(j);result.(j)];end
        end
        if pilot,continue,end
        b=boot(boot(:,2)==e,:);o=omit(omit(:,2)==e,:);
        assert(size(b,1)==20000 && size(o,1)==33)
        for cat=1:2
            if cat==1,t=b(:,[4 3 11]);else,t=o(:,[5 4 12]);end
            found=false(size(t,1),1);
            for h=find(result.status(:,6)>0)'
                r=result.status(h,:);ix=t(:,1)==r(3) & t(:,2)==r(4);
                assert(all(t(ix,3)>=r(9)-1e-7 & t(ix,3)<=r(10)+1e-7));found=found|ix;
            end
            assert(all(found))
            for sec=unique(ceil(t(:,1)/g))'
                sel=t(ceil(t(:,1)/g)==sec,3);
                counts=[counts;e cat sec numel(sel) min(sel) prctile(sel,[2.5 50 97.5]) max(sel)];
            end
        end
        h=radius(radius(:,2)==e & radius(:,3)==2 & radius(:,4)==2 & radius(:,6)==0,:);
        if h(10)==1
            ids=mass(mass(:,1)==h(13),2:3);x=accumarray(ids(:,1),ids(:,2),size(w));
            assert(abs(sum(abs(x-w))/2-h(12))<1e-8 && max(abs(accumarray(grp,x-w)))<1e-8)
            u=P*x;v=D*x;[pk,k]=max(v);tied=find(u>=max(u)*(1-1e-9));
            assert(numel(unique(ceil(tied/g)))>=2)
            for i=tied'
                cuts=[cuts;e h(13) h(12) i ceil(i/g) u(i)/max(u) k 1-v(i)/pk];
            end
        end
    end
    write(target,Z)
    if ~pilot
        fj_csv(target,'boundary',cuts,'law exposure_id tv selected section factor target loss')
        fj_csv(target,'samples',counts,'law category section samples minimum q025 median q975 maximum')
    end
    fprintf('Fixed condition probabilities, %s in %s. %d cells, %d strict. %.3f seconds.\n',...
        choice,ref,size(Z.status,1),sum(Z.status(:,6)==1),toc(timer))
end
end
function x=read0(p,k)
x=readmatrix(fullfile(p,string(k)+".csv"),'NumHeaderLines',1);
end
function write(root,S)
fj_csv(root,'screen',S.screen,'law position reference_upper choice_upper keep_reference keep_choice')
fj_csv(root,'cells',S.status,'law pair choice target section state min_slack max_slack min_loss max_loss low_gap high_gap')
fj_csv(root,'weights',S.weights,'law pair mode slot within')
fj_csv(root,'prices',S.prices,'law pair mode field position price')
fj_csv(root,'bands',S.bands,'law band lower upper cells')
end
function z=solve(D,P,group,w,g,law)
n=numel(w);ng=max(group);N=size(D,1);
L=full(sparse(group,(1:n)',1,ng,n));p=L*w;
assert(all(p>0)&&all(D>0,'all')&&all(P>0,'all'))
[E,U]=screen(D,w,group,p);
[F,V]=screen(P,w,group,p);
dd=find(U>=-1e-9);pp=find(V>=-1e-9);
z.screen=[repmat(law,N,1) (1:N)' U V U>=-1e-9 V>=-1e-9];
rows=[];proportions=zeros(0,5);prices=zeros(0,6);counter=0;
for i=pp'
    for j=dd'
        counter=counter+1;label=[law counter];
        ix=pp(pp~=i);jx=dd(dd~=j);desc=[ones(numel(ix),1) ix;2*ones(numel(jx),1) jx];
        H=[F(ix,:)-F(i,:);E(jx,:)-E(j,:)];
        if isempty(H),H=-ones(1,n)/ng;desc=[0 0];end
        H=H./max(max(abs(H),[],2),realmin);
        [lo,hi,x,r]=check_cell(H,L,group);
        assert(hi-lo<=1e-7 && hi>=lo-1e-9)
        state=(hi<-1e-9)-(lo>1e-9);
        assert(state~=0,'Resolve a cell with a zero-width or uncertain interior.')
        [proportions,prices]=capture(proportions,prices,label,desc,0,x,r);
        q=[NaN NaN NaN NaN];
        if state>0
            assert(F(i,:)*x>=max(F*x)-1e-8 && E(j,:)*x>=max(E*x)-1e-8)
            for m=1:2
                s=2*m-3;
                [a,b,u,v]=cost(s*E(i,:)',E(j,:)',H,L,group,x);
                assert(b-a<1e-7 && b>=a-1e-9)
                [proportions,prices]=capture(proportions,prices,label,desc,m,u,v);
                assert(F(i,:)*u>=max(F*u)-1e-8 && E(j,:)*u>=max(E*u)-1e-8)
                q(m)=1-s*b;q(m+2)=b-a;
                assert(abs(q(m)-(1-E(i,:)*u/max(E*u)))<1e-7)
            end
            assert(q(2)>=q(1)-1e-8)
        end
        rows=[rows;label i j ceil(i/g) state lo hi q];
    end
end
raw=sortrows(rows(rows(:,6)>0,9:10),[1 2]);
assert(~isempty(raw));bands=[];k=0;
for i=1:size(raw,1)
    if ~k || raw(i,1)>bands(k,4)+1e-7
        k=k+1;bands(k,:)=[law k raw(i,:) 1];
    else
        bands(k,4)=max(bands(k,4),raw(i,2));bands(k,5)=bands(k,5)+1;
    end
end
z.status=rows;z.weights=proportions;z.prices=prices;z.bands=bands;
end
function [E,u]=screen(D,w,group,p)
[best,pos]=max(D*w);E=D.*p(group)'/best;diff=E-E(pos,:);
u=zeros(size(D,1),1);
for j=1:numel(p),u=u+max(diff(:,group==j),[],2);end
end
function [a,b]=capture(a,b,label,desc,k,x,y)
i=find(x>0);j=find(y>0);
a=[a;repmat([label k],numel(i),1) i x(i)];
b=[b;repmat([label k],numel(j),1) desc(j,:) y(j)];
end
function o=opts()
persistent settings
if isempty(settings)
    settings=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off',...
        'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-10);
end
o=settings;
end
function [a,b,x,y]=check_cell(H,L,g)
[m,n]=size(H);k=size(L,1);
[v,~,flag,~,l]=linprog([zeros(n,1);1],[H -ones(m,1)],zeros(m,1),...
    [L zeros(k,1)],ones(k,1),[zeros(n,1);-Inf],[],opts());
assert(flag==1,'Cell feasibility solver did not return an optimum.')
x=max(0,v(1:n));x=x./(L(g,:)*x);
y=max(0,l.ineqlin);y=y/sum(y);b=max(H*x);a=sum(accumarray(g,H'*y,[],@min));
end
function [a,b,x,y]=cost(c,d,H,L,g,interior)
[m,n]=size(H);k=size(L,1);
[v,~,flag,~,l]=linprog([c;0],[H zeros(m,1)],zeros(m,1),...
    [L -ones(k,1);d' 0],[zeros(k,1);1],zeros(n+1,1),[],opts());
assert(flag==1,'Conditional ratio solver did not return an optimum.')
x=max(0,v(1:n));x=x./(L(g,:)*x);
violation=max(H*x);
if violation>-2e-14
    alpha=(violation+4e-14)/(violation-max(H*interior));
    assert(alpha<1 && alpha>=0)
    x=(1-alpha)*x+alpha*interior;
end
assert(max(H*x)<0 && max(abs(L*x-1))<1e-10)
y=max(0,l.ineqlin);b=(c'*x)/(d'*x);
eta=sum(accumarray(g,c+H'*y-b*d,[],@min));den=sum(accumarray(g,d,[],@min));
a=b+min(0,eta)/den;
end
