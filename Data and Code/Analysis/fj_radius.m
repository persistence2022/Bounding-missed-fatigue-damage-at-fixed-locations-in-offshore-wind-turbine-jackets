function R=fj_radius(P,w,group)
w=w(:);group=group(:);[k,n]=size(P);assert(k>0&&n==length(w)&&n==length(group))
assert(all(isfinite(P),'all')&&all(w>=0)&&abs(sum(w)-1)<1e-10)
[~,~,g]=unique(group);A=sparse(g,1:n,1,max(g),n);b=A*w;
M=max(abs(P),[],'all');if M==0,M=1;end
P=P/M;tol=5e-8;
p=zeros(n,1);q=zeros(k,1);high=Inf;low=0;flag=0;mx=NaN;at=NaN;
if all(P*w>=0)
    p=w;high=0;at=min(P*p);flag=1;
else
    peak=zeros(k,1);
    for j=1:numel(b),peak=peak+b(j)*max(P(:,g==j),[],2);end
    [s,i]=min(peak);
    if s < -1e-10
        q(i)=1;
    elseif k==1
        q(1)=1;
        [delta,~,x]=nearest(P',w,g);
        if isfinite(delta),p=x;high=delta;end
    else
        persistent opt
        if isempty(opt)
            opt=optimoptions('linprog','Display','off','Algorithm','dual-simplex-highs',...
                'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-10);
        end
        H=[-sparse(P) sparse(k,n);-speye(n) -speye(n)];
        Z=[A sparse(numel(b),n)];
        [x,~,st,~,L]=linprog([zeros(n,1);ones(n,1)],H,[zeros(k,1);-w],Z,b,zeros(2*n,1),[],opt);
        if st==1
            p=max(0,x(1:n));
            for j=1:numel(b)
                u=g==j;
                if b(j)>0,p(u)=p(u)*b(j)/sum(p(u));else,p(u)=0;end
            end
            high=sum(abs(p-w))/2;q=max(0,L.ineqlin(1:k));
        elseif st==-2
            [~,~,st,~,L]=linprog([zeros(n,1);1],[-P -ones(k,1)],zeros(k,1),...
                [A zeros(numel(b),1)],b,[zeros(n,1);-Inf],[],opt);
            if st==1,q=max(0,L.ineqlin);end
        end
    end
    if sum(q)>0
        q=q/sum(q);
        [low,mx]=nearest(P'*q,w,g);
        if mx < -1e-10 && isinf(high),flag=-1;end
        if isinf(low)&&flag~=-1,low=0;end
    end
    if isfinite(high)
        at=min(P*p);gap=high-low;
        if gap>=-tol && gap<=tol && at>=-1e-8 && max(abs(A*p-b))<1e-9,flag=1;end
    end
end
R=struct('status',flag,'p',p,'q',q,'lower',low,'upper',high,'maxmix',mx,'margin',at,'scale',M);
end
function [d,h,p]=nearest(v,w,g)
h=0;p=w;gain=zeros(size(w));to=ones(size(w));
for j=1:max(g)
    ii=find(g==j);[m,i]=max(v(ii));gain(ii)=m-v(ii);to(ii)=ii(i);h=h+m*sum(w(ii));
end
d=0;need=-v'*w;if need<=0,return,end
if h < -1e-12,d=Inf;return,end
[~,ord]=sort(gain,'descend');
for i=ord'
    if gain(i)<=0,break,end
    available=w(i)*gain(i);
    if need<=available
        step=min(w(i),need/gain(i));need=0;
    else
        step=w(i);need=need-available;
    end
    p(i)=p(i)-step;p(to(i))=p(to(i))+step;d=d+step;
    if need<=0,break,end
end
if need>1e-11,d=Inf;end
end
