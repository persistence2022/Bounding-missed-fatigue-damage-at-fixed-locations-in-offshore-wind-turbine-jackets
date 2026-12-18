function T=fj_support_check(G,S,full)
if nargin<3,full=true;end
n=numel(G.ids);nr=size(S,2);T=zeros(n,9);
if full,opp=1:size(S,1);else,opp=G.ids(:)';end
for k=1:n
    j=G.ids(k);d=G.decision{k};v=Inf;tests=0;
    if ~isempty(d.q)
        assert(all(d.q>=0) && abs(sum(d.q)-1)<1e-9 && all(d.opponents~=j))
        for r=1:nr
            a=S{j,r};if isempty(a),continue,end
            z=a(:,1).^2;den=fj_kernel(a,z);f=zeros(size(z));
            for i=find(d.q>0)'
                f=f+d.q(i)*fj_kernel(S{d.opponents(i),r},z);
            end
            v=min(v,min(f./den));tests=tests+numel(z);
        end
        assert(v>=d.L-1e-8*max(1,d.L))
    end
    [~,pick]=ismember(j,opp);assert(pick>0)
    A=d.weight;tot=zeros(numel(opp),1);assert(all(A(:,5)>=0))
    for row=1:size(A,1)
        r=A(row,1);z=A(row,2);
        for g=1:numel(opp)
            tot(g)=tot(g)+A(row,5)*fj_law(S{opp(g),r},z);
        end
    end
    assert(abs(tot(pick)-1)<1e-8)
    [~,j0]=max(tot);tot(pick)=0;
    [~,kk]=ismember(d.opponents,opp);u=max([0;tot(kk(:))]);
    assert(abs(u-d.U)<1e-8*max(1,u))
    if d.status>0,assert(max(tot)<1-1e-9 && opp(j0)==j),end
    if d.status<0,assert(v>1+1e-8),end
    T(k,:)=[j d.status d.L d.U v u max(tot) opp(j0) tests];
end
end
