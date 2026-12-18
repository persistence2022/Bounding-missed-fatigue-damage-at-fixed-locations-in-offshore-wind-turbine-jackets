function [x,info,data]=fj_augment_solve(K,branches,pins,alpha)
pins=unique(pins(:));time=tic;F=[];terms=[];history=[];x=[];
for b=branches
    k=K{b};
    [y,r,z]=fj_seedrows(k.S,k.Q);n=numel(r);assert(all(max(y,[],2)>0))
    terms=[terms;size(F,1)+(1:n)' b*ones(n,1) r z ones(n,1)];
    F=[F;y./max(y,[],2)];
end
lower=0;resolved=false;steps=0;
for iter=1:100
    steps=iter;
    [x,lower]=solve_rows(F,pins,alpha);
    sampled=min(max(F(:,x),[],2));assert(sampled>=alpha-1.1e-8)
    lo=1;hi=1;next=[];newrows=[];
    for b=branches
        k=K{b};v=fj_retain(k.S,k.Q,k.active,x);
        lo=min(lo,v.L);hi=min(hi,v.U);
        if isempty(v.all),continue,end
        js=v.all(v.all(:,3)<alpha-1.1e-8,1);
        for j=js(:)'
            t=v.weights(v.weights(:,1)==j,[2,3,6]);
            y=realization(k.S,t);assert(y(j)>0 && max(y(x))<alpha-1e-8)
            next(end+1,:)=y;
            newrows=[newrows;repmat([size(F,1)+size(next,1),b],size(t,1),1) t];
        end
    end
    history=[history;iter,size(F,1),lower,sampled,lo,hi,size(next,1)];
    if lo>=alpha,resolved=true;break,end
    if isempty(next) || iter==100,break,end
    F=[F;next];terms=[terms;newrows];
end
if ~resolved
    x=pins;
    for b=branches,x=union(x,K{b}.active);end
    lo=1;hi=1;
end
assert(numel(x)>=lower&&all(ismember(pins,x)))
info=[numel(pins),lower,numel(x),numel(x)-numel(pins),lo,hi,lower==numel(x),steps,size(F,1),toc(time)];
[r,i]=find(F>=alpha-1e-8);data=struct('terms',terms,'history',history,'incidence',[r,i]);
end
function [x,lower]=solve_rows(F,pins,a)
satisfied=any(F(:,pins)>=a-1e-8,2);
if all(satisfied),x=pins;lower=numel(x);return,end
H=F(~satisfied,:);mask=H>=a-1e-8;assert(~any(mask(:,pins),'all')&&all(any(mask,2)))
[~,order]=sort(mean(F,1),'descend');
[uniqueCols,idx]=unique(mask(:,order)','rows','stable');
valid=any(uniqueCols,2);columns=order(idx(valid));A=unique(uniqueCols(valid,:)','rows');
n=numel(columns);
if any(all(A,1))
    selected=columns(find(all(A,1),1));
else
    obj=1-.25*mean(F(:,columns),1)'/n;
    opt=optimoptions('intlinprog','Display','off','RelativeGapTolerance',1e-9,'AbsoluteGapTolerance',1e-9);
    [u,~,flag]=intlinprog(obj,1:n,-sparse(double(A)),-ones(size(A,1),1),[],[],zeros(n,1),ones(n,1),opt);
    assert(flag==1&&all(any(A(:,u>.5),2))&&max(abs(round(u)-u))<1e-6)
    selected=columns(u>.5);
end
x=unique([pins;selected(:)]);lower=numel(x);
end
function f=realization(S,T)
n=size(S,1);f=zeros(1,n);
for i=1:size(T,1)
    r=T(i,1);z=T(i,2);coef=T(i,3);assert(coef>=0)
    for j=1:n
        a=S{j,r};v=a(:,2).*a(:,1).^3;
        if z>0,v=v.*min(a(:,1).^2,z);end
        f(j)=f(j)+coef*sum(v);
    end
end
assert(max(f)>0)
f=f/max(f);
end
