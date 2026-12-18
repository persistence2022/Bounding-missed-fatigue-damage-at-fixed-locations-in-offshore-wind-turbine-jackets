function [B,ex]=fj_bridge(D,P,r,z,ii,jj,n,maxgap)
if nargin<8,maxgap=4e-9;end
assert(size(D,1)==size(P,1) && all(D(:,jj)>0) && all(P(:,n)>0))
others=[1:n-1 n+1:size(P,2)];X=P(:,n);Y=D(:,jj);b=D(:,ii)./Y;
H=(X-P(:,others))./Y;scale=max(abs(H),[],1);scale(scale==0)=1;
A=H./scale;k=numel(others);w=ones(size(b));
[~,worst]=min(b);[~,minh]=min(A,[],1);[~,maxh]=max(A,[],1);
lines=unique([worst;minh(:);maxh(:);find([true;diff(r)~=0]);find([diff(r)~=0;true])]);
persistent opt
if isempty(opt)
    opt=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off',...
        'ConstraintTolerance',1e-9,'OptimalityTolerance',1e-9);
end
kiter=0;best=0;hi=Inf;cert=zeros(k,1);wp=[];tested=0;full=false;
while kiter<500
    kiter=kiter+1;tested=tested+numel(lines);
    [x,~,flag,~,lm]=linprog([zeros(k,1);-1],[A(lines,:),w(lines)],b(lines),[],[],[zeros(k,1);-Inf],[],opt);
    if flag~=1
        if full,error('fj:transfer','Failed to certify a proxy optimum. Exit %d',flag),end
        lines=(1:numel(b))';full=true;continue
    end
    lambda=max(0,x(1:k))./scale(:);pp=max(0,lm.ineqlin);pp=pp/sum(pp);
    keep=pp>0;pv=pp(keep);ix=lines(keep);value=pv'*b(ix);actual=pv./Y(ix);
    t=actual'*P(ix,:);res=(max(t)-t(n))/t(n);
    if res<1e-8 && value<hi
        hi=value;wp=[r(ix),z(ix),pv,Y(ix),actual];err=res;
    end
    v=b-H*lambda;[lower,row]=min(v);
    if lower>=best,best=lower;cert=lambda;end
    if hi-best<maxgap*max(1,hi),break,end
    [~,s]=mink(v,min(6,numel(v)));
    new=setdiff([s;row],lines);
    if isempty(new)
        if full || isfinite(hi),break,end
        lines=(1:numel(b))';full=true;
    else,lines=[lines;new];end
end
assert(~isempty(wp) && best-hi<1e-7*max(1,hi) && abs(sum(wp(:,3))-1)<1e-9)
B=[best hi kiter numel(lines) size(wp,1) err numel(b) tested];
ex=struct('p',wp,'q',[others(:) cert]);
end
