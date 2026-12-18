function [F,rows]=fj_gate_rows(y,stations,lo,hi,cap,n)
if nargin<6,n=1024;end
y=y(:);stations=stations(:);lo=lo(:);hi=hi(:);
assert(all(y>0) && all(lo<=hi) && max(lo)>=cap && cap>=0)
[top,j]=max(y);base=accumarray(stations,y,[n 1],@max,0);
F=base'/top;rows=[0 j -1 top top nnz(y)];
stop=min(cap,hi);alive=stop>=0;
for e=unique(stop(alive))'
    certain=lo>=e;strongest=max(y(certain));
    use=find(stop==e & y>=strongest);
    if isempty(use),continue,end
    power=accumarray(stations(certain),y(certain),[n 1],@max,0)';
    r=min(1,power./y(use));
    r(sub2ind(size(r),(1:numel(use))',stations(use)))=1;
    F=[F;r];rows=[rows;ones(numel(use),1) use e+0*use y(use) strongest+0*use nnz(certain)+0*use];
end
assert(all(max(F,[],2)==1))
end
