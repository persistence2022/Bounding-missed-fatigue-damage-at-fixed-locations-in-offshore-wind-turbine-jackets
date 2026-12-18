function [lo,penalty,w,guard]=fj_ratio_bound(A,c,d,opt)
S=kron(eye(11),ones(1,3));T=diff(S,1,1);
assert(all(isfinite(d)&d>0))
[u,y,flag,~,dual]=linprog(c,-A,zeros(size(A,1),1),[T;d],[zeros(10,1);1],zeros(33,1),[],opt);
assert(flag==1)
v=reshape(max(0,u),3,11);v=v./sum(v,1);w=v(:);
penalty=max(0,dual.ineqlin);r=c-penalty'*A;
mass=sum(min(reshape(d,3,11),[],1));
guard=sum(min(reshape(r-y*d,3,11),[],1));
lo=y+min(0,guard/mass)-2e-9;
check=sum(min(reshape(r-lo*d,3,11),[],1));
assert(check>1e-10 && min(A*w)>-1e-8)
assert(abs(c*w/(d*w)-lo)<1e-7)
end
