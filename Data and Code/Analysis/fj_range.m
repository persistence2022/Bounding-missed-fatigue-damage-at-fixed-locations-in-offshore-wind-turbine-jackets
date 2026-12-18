function [q,s]=fj_range(x)
if min(x)==max(x)
    q=zeros(1,10);if nargout>1,s=zeros(0,2);end
    return
end
c=rainflow(x);c=c(c(:,2)>0,:);r=c(:,2);w=c(:,1);
r3=r.^3; r5=r.^5;
air=min(r5/10^16.13,r3/10^12.48);cp=min(r5/10^16.13,r3/10^12.18);
a=w'*air;b=w'*cp;
q=[w'*r3,w'*r5,a,b,(w'*r3)/10^12.03,max(r),sum(w),2*(w'*r),...
    w'*(air.*(r>=10^((16.13-12.48)/2))),w'*(cp.*(r>=10^((16.13-12.18)/2)))];
if nargout>1,s=[r,w];end
end
