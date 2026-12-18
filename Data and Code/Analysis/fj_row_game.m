function [score,lam,initial,t,where]=fj_row_game(P,y,w,target)
persistent opt
if isempty(opt),opt=optimoptions('linprog','Algorithm','dual-simplex-highs',...
        'ConstraintTolerance',1e-9,'OptimalityTolerance',1e-9,'Display','off');end
k=size(P,1);assert(numel(w)==k&&size(P,2)==numel(y)&&min(y)>0)
lam=max(w(:)',0);lam=lam/sum(lam);assert(all(isfinite(lam)))
[initial,i]=min((lam*P)./y);score=initial;where=i;t=0;
if k==1||initial>=target,return,end
active=zeros(1,60);
while t<numel(active)
    if any(active(1:t)==i),break,end
    t=t+1;active(t)=i;b=active(1:t);
    A=[-(P(:,b)./y(b))' ones(t,1)];
    [u,~,flag]=linprog([zeros(k,1);-1],A,zeros(t,1),[ones(1,k) 0],1,...
        zeros(k+1,1),[],opt);
    assert(flag==1)
    q=max(u(1:k)',0);q=q/sum(q);
    [test,i]=min((q*P)./y);
    if test>score,score=test;lam=q;where=i;end
    if score>=target||u(end)-score<2e-9,break,end
end
assert(min(lam)>=0&&abs(sum(lam)-1)<1e-13)
end
