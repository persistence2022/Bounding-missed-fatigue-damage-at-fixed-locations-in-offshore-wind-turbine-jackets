function a=fj_prefix(book)
assert(numel(book)==4)
a=cell(4,1);n=0;
for k=1:4
    f=book{k};if isempty(f),a{k}=zeros(0,1);continue,end
    w=2*f(:,2);assert(all(w==round(w) & w>=0))
    y=sort(repelem(f(:,1),w),'descend');a{k}=cumsum(y(:));n=max(n,numel(y));
end
for k=1:4
    m=numel(a{k});
    if m==0,a{k}=zeros(n,1);
    elseif m<n,a{k}(m+1:n)=a{k}(m);end
end
end
