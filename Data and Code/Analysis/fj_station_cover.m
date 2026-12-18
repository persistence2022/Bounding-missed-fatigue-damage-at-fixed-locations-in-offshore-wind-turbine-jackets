function [selected,minimum,certificate]=fj_station_cover(ratios,threshold)
tol=1e-8;
assert(all(isfinite(ratios),'all') && all(ratios>=0,'all') && all(max(ratios,[],2)>=threshold+tol))
[~,ord]=sort(mean(ratios,1),'descend');
lo=ratios>=threshold-tol;hi=ratios>=threshold+tol;
[light,n1]=exact(lo,ord);
minimum=numel(light);
if isequal(hi,lo)
    selected=light;n2=n1;
else
    [selected,n2]=exact(hi,ord);
end
[retained,worst]=min(max(ratios(:,selected),[],2));
assert(retained>=threshold && numel(selected)>=minimum)
certificate=[minimum numel(selected) retained worst n1 n2 nnz(lo~=hi)];
end
function [choice,n]=exact(a,ord)
[z,k]=unique(a(:,ord)','rows','stable');keep=any(z,2);valid=ord(k(keep));
A=unique(z(keep,:)','rows');n=numel(valid);
one=find(all(A,1),1);
if ~isempty(one),choice=valid(one);return,end
opt=optimoptions('intlinprog','Display','off','RelativeGapTolerance',1e-10,'AbsoluteGapTolerance',1e-10);
cost=1+(.25/n^2)*(0:n-1)';
[x,~,flag]=intlinprog(cost,1:n,-sparse(double(A)),-ones(size(A,1),1),[],[],zeros(n,1),ones(n,1),opt);
assert(flag==1 && max(abs(x-round(x)))<1e-6)
choice=sort(reshape(valid(x>.5),[],1));
assert(all(any(a(:,choice),2)))
end
