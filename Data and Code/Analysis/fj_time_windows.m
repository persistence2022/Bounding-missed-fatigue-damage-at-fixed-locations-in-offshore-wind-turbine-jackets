function [cycles,damage,hits]=fj_time_windows(y,t,mask)
assert(numel(t)==numel(y)&&size(mask,1)==length(t))
u=rainflow(y);u=u(u(:,2)>0,:);i=u(:,4);j=u(:,5);r=u(:,2);
assert(all(i<=j & i>=1 & j<=length(t)) && max(abs(abs(y(i)-y(j))-r))<1e-9*max(r))
cycles=[u(:,1:3) t(i) t(j)];
a=r.^3;b=r.^5;
damage=u(:,1).*[min(b/10^16.13,a/10^12.48) min(b/10^16.13,a/10^12.18) a/10^12.03];
hits=zeros(length(r),3,size(mask,2));
for h=1:size(mask,2)
    g=mask(:,h);p=[0;cumsum(double(g))];one=g(i)|g(j);both=g(i)&g(j);span=p(j+1)>p(i);
    assert(all(~one | span))
    hits(:,:,h)=[one both span];
end
end
