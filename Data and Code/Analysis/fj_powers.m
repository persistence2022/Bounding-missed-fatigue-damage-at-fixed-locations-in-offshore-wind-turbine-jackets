function [b,coef]=fj_powers(p,n,g)
m=size(p,2);
assert(mod(m,2)==0 && m>=4 && all(p>=0,'all'));
assert(mod(g,m)==0);
a=(0:g-1)*360/g;D=360/m;left=floor((0:g-1)*m/g)+1;
right=mod(left,m)+1;oi=mod(left-1+m/2,m)+1;oj=mod(right-1+m/2,m)+1;
h=a-(left-1)*D;
t=sind(D-h)/sind(D);u=sind(h)/sind(D);c=(t+u-1)/2;
v=p.^(1/n);da=v(:,oi)-v(:,left);db=v(:,oj)-v(:,right);
b=max(0,t.*v(:,left)+u.*v(:,right)+c.*min(da,db)).^n;
b=b*(1+2e-11);
if nargout>1
    coef=[left;right;oi;oj;t;u;c];
end
end
