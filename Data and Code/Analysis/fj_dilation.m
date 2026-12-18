function [value,limit,k]=fj_dilation(x)
a=sqrt(108/125);b=6*a/5;p=5*a^4;q=4*a^5;
limit=p/(1+q);k=[a b p q];
assert(isreal(x)&&all(x>=0,'all'))
value=zeros(size(x));lower=x<=1/b;upper=x>=1/a;
value(lower)=x(lower).^3;value(upper)=x(upper).^5;
ix=~(lower|upper);v=x(ix);value(ix)=v./(p-q*v);
end
