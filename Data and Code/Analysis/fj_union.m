function T=fj_union(A,B)
x=union(A.x,B.x);a=fj_eval(A,x);b=fj_eval(B,x);d=a-b;
ix=find((d(1:end-1)<0&d(2:end)>0)|(d(1:end-1)>0&d(2:end)<0));
if ~isempty(ix)
    xx=x(ix)+(x(ix+1)-x(ix)).*(d(ix)./(d(ix)-d(ix+1)));
    x=union(x,xx);a=fj_eval(A,x);b=fj_eval(B,x);
end
y=max(a,b);d=a-b;mid=d+[d(2:end);d(end)];
right=mid<0;
ia=discretize(x,[A.x;Inf]);ib=discretize(x,[B.x;Inf]);
id=A.id(ia);id(right)=B.id(ib(right));
onA=(A.x(ia)==x);onB=(B.x(ib)==x);
ix=(~right & onA)|(right & onB)|[true;diff(id)~=0];
T=struct('x',x(ix),'y',y(ix),'id',id(ix));
assert(T.x(1)==0 && T.y(1)==0 && all(diff(T.x)>0))
end
