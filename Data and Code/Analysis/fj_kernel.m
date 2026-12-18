function f=fj_kernel(s,z)
assert(all(z>=0,'all') && all(isfinite(z),'all'))
if isempty(s),f=zeros(size(z));return,end
x=s(:,1).^2;v=s(:,2).*s(:,1).^3;
if numel(z)*numel(x)<2048
    f=reshape(v'*min(x,z(:)'),size(z));
else
    [x,j]=sort(x);v=v(j);
    a=[0;cumsum(v.*x)];b=[flipud(cumsum(flipud(v)));0];
    [q,l]=unique(x,'last');k=discretize(z(:),[0;q;Inf]);h=[1;l+1];
    ix=h(k);
    f=reshape(a(ix)+z(:).*b(ix),size(z));
end
end
