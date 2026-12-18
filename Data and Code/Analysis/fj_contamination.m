function [r,cert,alloc]=fj_contamination(X,g,m)
[n,N]=size(X);G=N/m;assert(mod(n,g)==0&&mod(N,m)==0&&min(X(:))>=0);
u=ones(N,1)/m;initial=X*u;[scale,i]=max(initial);assert(scale>0)
s=ceil(i/g);same=(s-1)*g+(1:g);S=X/scale;E=S-S(i,:);assert(max(sum(E,2))<1e-8)
v=sum(E,2)/m;H=sum(reshape(max(reshape(E,n,m,G),[],2),n,G),2);H(i)=-Inf;
r0=inf(n,1);sel=H>1e-11;r0(sel)=max(0,-v(sel)./(H(sel)-v(sel)));
[p,point]=min(r0);if isinf(p),point=0;p=NaN;end
other=ceil((1:n)'/g)~=s;
test=find(other&H>=-1e-10);passed=sum(other)-numel(test);excl=max(H(other&H<-1e-10),[],'all');if isempty(excl),excl=-Inf;end
cert=zeros(numel(test),7+g);alloc=zeros(numel(test),N);lower=Inf;upper=Inf;id=0;
opt=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off','ConstraintTolerance',1e-10,'OptimalityTolerance',1e-10);
A=kron(eye(G),ones(1,m));tol=2e-9;
for k=1:numel(test)
    j=test(k);Delta=S(j,:)-S(same,:);mu=Delta*u;
    [z,~,exit,~,dual]=linprog([zeros(1,N) -1],[-Delta ones(g,1)],zeros(g,1),...
        [A zeros(G,1)],ones(G,1),[zeros(N,1);-Inf],[],opt);
    assert(exit==1)
    if z(end)>4*tol
        [z,~,exit,~,dual]=linprog([zeros(1,N) 1],[-Delta mu],mu-tol,...
            [A -ones(G,1)],zeros(G,1),zeros(N+1,1),[ones(N,1);1],opt);
        assert(exit==1&&z(end)>0)
        h=z(end);q=reshape(max(0,z(1:N)),m,[]);q=q./sum(q,1);q=(1-h)*u+h*q(:);
        assert(min(Delta*q)>tol/2)
        alloc(k,:)=q';status=1;
        if h<upper,upper=h;id=j;end
    else
        assert(z(end)<-1e-10,'Recheck an unresolved end tie')
        h=NaN;status=0;
    end
    L=max(0,dual.ineqlin);L=L./sum(L);
    R=L'*Delta;d0=R*u;d1=sum(max(reshape(R,m,[]),[],1));
    if status
        assert(d1>0&&d0<1e-10)
        b=max(0,(-d0-2e-11)/(d1-d0));
        assert(b<=h+1e-10&&h-b<1e-5)
        lower=min(lower,b);
    else
        b=NaN;assert(d1<-1e-10);excl=max(excl,d1);
    end
    cert(k,:)=[j H(j) status d0 d1 b h L'];
end
if id>0
    q=alloc(test==id,:)';scores=X*q;
    [~,winner]=max(scores);assert(~ismember(winner,same)&&lower<=upper+1e-10&&upper-lower<1e-5)
    margin=(scores(id)-max(scores(same)))/scale;
else
    lower=NaN;upper=NaN;winner=0;margin=NaN;
end
if isinf(excl),excl=NaN;end
r=[i s scale point p passed numel(test) sum(cert(:,3)==1) lower upper id winner margin excl];
end
