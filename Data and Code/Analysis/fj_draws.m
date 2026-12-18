function W=fj_draws(d,B,seed)
g=unique(d.jobs.group)';s0=rng;clean=onCleanup(@()rng(s0));rng(seed,'twister');
W=zeros(d.nr,B);
for cell=g
    j=find(d.jobs.group==cell);n=numel(j);assert(n>=2)
    u=randi(n,n,B);
    for k=1:n
        W(j(k),:)=sum(u==k,1)*(sum(d.w(j))/n);
    end
    assert(max(abs(sum(W(j,:),1)-sum(d.w(j))))<1e-9)
end
end
