function [bad,goal,state_margin]=fj_conflicts(Y,gamma)
n=size(Y,2);assert(n>=2&&n<=11 && min(Y(:))>=0&&all(max(Y,[],1)>0))
q=Y./max(Y,[],1);state_margin=min(abs(q(:)-gamma));
code=(q>=gamma)*(2.^(0:n-1))';m=(0:2^n-1)';
good=false(length(m),1);good(code+1)=true;
for j=0:n-1
    b=m(~bitget(m,j+1))+1;good(b)=good(b)|good(b+2^j);
end
small=~good;
for j=0:n-1
    b=m(logical(bitget(m,j+1)))+1;small(b)=small(b)&good(b-2^j);
end
bad=m(small);goal=good;
assert(all(good([1,1+2.^(0:n-1)])))
end
