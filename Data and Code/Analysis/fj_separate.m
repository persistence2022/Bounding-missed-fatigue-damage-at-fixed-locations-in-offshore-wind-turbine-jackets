function [gap,why,nchecked]=fj_separate(Bj,B,q)
nr=size(Bj,2);why=zeros(nr,3);nchecked=0;ix=find(q>0)';
for r=1:nr
    f=Bj{r};
    if isempty(f),why(r,:)=[r,NaN,Inf];continue,end
    z=f.z;y=fj_get(f,z);a=zeros(size(z));
    for i=ix,a=a+q(i)*fj_get(B{i,r},z);end
    [w,l]=min(a./y);
    why(r,:)=[r,z(l),w];nchecked=nchecked+numel(z);
end
gap=min(why(:,3));
end
