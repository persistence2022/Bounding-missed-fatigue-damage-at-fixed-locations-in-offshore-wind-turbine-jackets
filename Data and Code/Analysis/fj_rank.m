function [W,H,bc,v,coef]=fj_rank(a,t,B,ng)
if nargin<4,ng=8;end
assert(numel(a)==4 && t>=0 && t<360 && ng>=1)
a=a(:);L=floor(t/90)+1;k=mod(L-1+(0:3),4)+1;
a=a(k);h=t-(L-1)*90;u=cosd(h);w=sind(h);c=(u+w-1)*0.5;
coef=[u-c w -c 0;u w-c 0 -c];
assert(all(coef(:,1:2)>=-1e-13,'all') && c>=-1e-13)
d=numel(a{1});assert(all(cellfun(@numel,a)==d))
if d==0
    W=0;H=0;bc=[0 0];v=[];return
end
D1=(u-c)*a{1}+w*a{2}+c*a{3};
D2=u*a{1}+(w-c)*a{2}+c*a{4};
v=diff([0;min(D1,D2)]);
tol=1e-10*max([D1(end),D2(end),realmin]);
assert(min(v)>=-tol && all(diff(v)<=2*tol))
v=sort(max(v,0),'descend');v=v(v>0);
v=v*(1+2e-11);
if isempty(v),W=0;H=0;bc=[0 0];return,end
u3=0.5*v.^3;u5=u3.*v.^2;bc=min(reshape(B,1,2),[sum(u3) sum(u5)]*(1+2e-11));
id=max(1,min(ng,1+floor(ng*(cumsum(u3)-0.5*u3)/sum(u3))));
W=accumarray(id,u3,[ng,1]);H=accumarray(id,u5,[ng,1]);
h=W>0;W=flipud(W(h));H=flipud(H(h));
end
