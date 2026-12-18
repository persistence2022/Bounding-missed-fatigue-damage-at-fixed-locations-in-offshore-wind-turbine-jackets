function [results,path]=fj_set_margin(S,weight,g,dose,group,e,threshold)
n=numel(dose);assert(n==size(S,1) && size(S,2)==numel(weight))
inside=ismember(ceil((1:n)'/g),group);ii=find(inside);oo=find(~inside);
a=max(dose(inside));b=max(dose(~inside));assert(a>0 && b>0)
loss0=max(0,1-a/b);need=a./((1-threshold)*b);
range=max(0,tanh(log(need(:))./[10 6]));
cap=max([range(:,2);.05]);assert(cap<1)
loc=find((inside & dose>=a*(1-cap)^2*(1-1e-12))|...
      (~inside & dose>=b/(1+cap)^2*(1-1e-12)));
A=find(inside(loc));B=find(~inside(loc));assert(~isempty(A)&&~isempty(B))
f=cell(length(loc),1);
if e<3
    cut=10.^(16.13-[12.48 12.18]);
    for j=1:numel(loc),f{j}=fj_annual_bank(S(loc(j),:),weight);end
end
results=zeros(numel(threshold),15);
for k=1:length(threshold)
    goal=threshold(k);l=0;h=range(k,2);
    if need(k)>1
        for step=1:42
            m=(h+l)/2;[u,v]=scores(m);
            if u>(1-goal)*v,l=m;else,h=m;end
        end
    end
    [u,v,i,j]=scores(h);actual=max(0,1-u/v);
    assert(h-l<=1e-10 && h+1e-8>=range(k,1))
    assert((need(k)<=1 && actual>=goal-1e-8)||abs(u/v+goal-1)<1e-8)
    results(k,:)=[goal loss0 a b range(k,:) l h u v i j actual numel(A) numel(B)];
end
rho=unique([(0:.001:.05)';results(:,8)]);path=zeros(numel(rho),6);
for h=1:numel(rho)
    [u,v,i,j]=scores(rho(h));path(h,:)=[rho(h) u v i j max(0,1-u/v)];
end
assert(all(diff(path(:,6))>=-1e-10) && all(diff(results(:,8))>=-1e-10))
    function [one,two,i1,i2]=scores(eps0)
        x=1-eps0;y=1+eps0;
        if e==3
            [one,id1]=max(dose(inside)*x^3);[two,id2]=max(dose(~inside)*y^3);
            i1=ii(id1);i2=oo(id2);return
        end
        q=zeros(size(loc));mult=y*ones(size(q));mult(A)=x;
        for h0=1:length(loc)
            r=mult(h0);q(h0)=r^5*fj_get(f{h0},cut(e)/r^2)/10^16.13;
        end
        [one,id1]=max(q(A));[two,id2]=max(q(B));
        i1=loc(A(id1));i2=loc(B(id2));
    end
end
