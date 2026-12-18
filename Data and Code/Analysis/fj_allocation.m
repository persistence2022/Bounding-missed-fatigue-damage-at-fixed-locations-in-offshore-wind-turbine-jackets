function [x,w]=fj_allocation(g,start,n)
if nargin<2,start=0;n=10^g;end
m=[3 0 0;0 3 0;0 0 3;2 1 0;2 0 1;1 2 0;1 0 2;0 2 1;0 1 2;1 1 1];
p=factorial(3)./prod(factorial(m),2);assert(sum(p)==27)
assert(g>=1&&g<=11&&start+n<=10^g)
id=(start:start+n-1)';x=zeros(n,3*g);w=ones(n,1);
for k=1:g
    j=mod(id,10)+1;id=floor(id/10);
    x(:,3*k-2:3*k)=m(j,:)/3;
    w=w.*p(j);
end
end
