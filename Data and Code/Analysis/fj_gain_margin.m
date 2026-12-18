function R=fj_gain_margin(incumbent,rival,w,law,loss,mutable)
w=w(:);nr=length(w);mutable=logical(mutable);
assert(size(mutable,1)==nr && all(w>0) && loss>=0 && loss<1)
k=size(mutable,2);record=cell(nr,1);p=zeros(nr,1);q=p;st=p;br=p;
for r=1:nr
    x=incumbent{r};y=rival{r};
    p(r)=score(x,1,law);q(r)=score(y,1,law);
    record{r}=curve([x(:,1);y(:,1)],[-x(:,2);(1-loss)*y(:,2)],law);
    st(r)=numel(record{r}.stationary);br(r)=numel(record{r}.breaks);
end
den=w'*p;assert(den>0)
limit=.2;cent=((1-loss)*q-p);
x0=zeros(nr,1);z0=x0;
for r=1:nr,[x0(r),z0(r)]=best(record{r},0);end
assert(max(abs(z0-1))<1e-10 && w'*abs(x0-cent)/den<1e-9)
trials=nan(k,10);example=zeros(nr,k);parts=zeros(nr,4,k);
for a=1:k
    free=mutable(:,a);lo=0;hi=limit;
    initial=w'*cent/den;
    [gap,u]=compare(limit);upper=gap;state=0;
    if initial>=0
        hi=0;lo=0;state=1;[gap,u]=compare(0);
    elseif upper < -1e-10
        lo=Inf;hi=Inf;state=-1;
    elseif upper>=1e-10
        for it=1:40
            mid=(hi+lo)/2;
            value=compare(mid);
            if value>=0,hi=mid;else,lo=mid;end
        end
        state=1;[gap,u]=compare(hi);
        assert(hi-lo<1e-10)
    end
    example(:,a)=u;ap=zeros(nr,1);aq=ap;
    for r=1:nr
        ap(r)=score(incumbent{r},u(r),law);aq(r)=score(rival{r},u(r),law);
    end
    check=w'*((1-loss)*aq-ap)/den;
    assert(abs(check-gap)<1e-8 && all(u>=.8-1e-12 & u<=1.2+1e-12) && all(u(~free)==1))
    if state==1,assert(gap>=-1e-8);end
    parts(:,:,a)=[p q ap aq];
    trials(a,:)=[state lo hi initial upper gap check 1-(w'*ap)/(w'*aq) sum(br) sum(st)];
end
R=struct('trials',trials,'gain',example,'parts',parts);
    function [val,v]=compare(rho)
        t=cent;v=ones(nr,1);
        for j=reshape(find(free),1,[]),[t(j),v(j)]=best(record{j},rho);end
        val=w'*t/den;
    end
end
function y=score(S,a,e)
r=a*S(:,1);n=S(:,2);
if e==3,y=n'*r.^3/10^12.03;
else,u=[12.48,12.18];y=n'*min(r.^5/10^16.13,r.^3/10^u(e));end
end
function T=curve(r,b,e)
if e==3
    a=b'*r.^3/10^12.03;c=0;kn=zeros(0,1);points=kn;
else
    u=[12.48,12.18];p=10^u(e);K=sqrt(10^16.13/p);
    v=K./r;z=(v>.8 & v<1.2);
    a0=b.*r.^3/p;c0=b.*r.^5/10^16.13;
    [kn,~,g]=unique(v(z));h=length(kn);
    da=accumarray(g,a0(z),[h 1]);dc=accumarray(g,c0(z),[h 1]);
    a=sum(a0(v<=.8))+[0;cumsum(da)];
    c=sum(c0(v>=1.2))+[flipud(cumsum(flipud(dc)));0];
    lo=[.8;kn];hi=[kn;1.2];valid=c<0 & a>0;
    t=zeros(size(a));t(valid)=sqrt(-3*a(valid)./(5*c(valid)));
    points=t(valid & t>lo & t<hi);
end
T=struct('A',a,'B',c,'breaks',kn,'stationary',points,'all',[kn;points]);
end
function [v,a]=best(T,rho)
x=T.all;u=1-rho;z=1+rho;
x=[u;z;1;x(x>u&x<z)];
if isempty(T.breaks),y=(T.A+T.B*x.^2).*x.^3;
else
    bin=discretize(x,[-Inf;T.breaks;Inf]);
    y=(T.A(bin)+T.B(bin).*x.^2).*x.^3;
end
[v,i]=max(y);a=x(i);
end
