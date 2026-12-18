function [lower,q,upper,x,r]=fj_place_mix(B,z)
persistent opt
if isempty(opt),opt=optimoptions('linprog','Algorithm','dual-simplex-highs','Display','off',...
        'ConstraintTolerance',1e-9,'OptimalityTolerance',1e-9);end
[z0,n]=size(z);k=size(B,1);g=n/3;
assert(z0==1&&all(z>0)&&size(B,2)==n&&k>=1)
s=mean(z);T=z/s;B0=B/s;
G=kron(eye(g),ones(3,1));
A=[-B0' G T';zeros(1,k) -ones(1,g) 0];m=[ones(1,k),zeros(1,g+1)];
[Y,~,flag,~,dual]=linprog([zeros(k+g,1);-1],A,zeros(n+1,1),m,1,...
    [zeros(k,1);-inf(g,1);0],[],opt);
assert(flag==1)
q=max(0,Y(1:k));q=q/sum(q);
x=reshape(max(dual.ineqlin(1:n),0),3,g);assert(all(sum(x,1)>0))
x=x./sum(x,1);x=x(:);
[lower,~,~,r]=fj_share_ratio(q'*B,z);
upper=max(B*x)/(z*x)+2e-10;
assert(lower<=upper+1e-9&&upper-lower<2e-7*max(1,upper))
end
