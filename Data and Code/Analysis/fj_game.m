function [q,L,p,U]=fj_game(A)
if any(~isfinite(A),'all')||min(A,[],'all')<0||isempty(A)
    error('Invalid payoff')
end
[n,k]=size(A);
if k==1
    [L,h]=min(A);q=1;p=zeros(n,1);p(h)=1;U=L;return
end
if n==1
    [L,h]=max(A);q=zeros(k,1);q(h)=1;p=1;U=L;return
end
persistent opts
if isempty(opts)
    opts=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off',...
        'ConstraintTolerance',1e-9,'OptimalityTolerance',1e-9);
end
[x,~,flag,~,lambda]=linprog([zeros(k,1);-1],[-A,ones(n,1)],zeros(n,1),...
    [ones(1,k),0],1,zeros(k+1,1),[],opts);
if flag~=1,error('fj:lp','No primal/dual solution. Exit %d',flag),end
q=max(0,x(1:k));q=q/sum(q);
p=max(0,lambda.ineqlin);p=p/sum(p);
L=min(A*q);U=max(A'*p);
assert(isfinite(L) && isfinite(U) && L-U<1e-7*max(1,U))
end
