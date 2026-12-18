function T=fj_packed(G,S,full)
if nargin<3,full=true;end
n=numel(G.ids);nr=size(S,2);T=zeros(n,9);
if full,opp=(1:size(S,1))';else,opp=G.ids(:);end
[is,loc]=ismember(G.ids,opp);assert(all(is))
[t,~,back]=unique(G.witness(:,2:3),'rows');nt=size(t,1);
[hit,index]=ismember(G.witness(:,1),G.ids);assert(all(hit))
R=sparse(back,index,G.witness(:,6),nt,n);assert(all(nonzeros(R)>=0))
assert(numel(opp)*nt*8<3e9,'Large matrix. Use fj_support_check for the same audit.')
D=zeros(numel(opp),nt);
for r=1:nr
    cols=find(t(:,1)==r);
    if isempty(cols),continue,end
    z=reshape(t(cols,2),1,[]);m3=z==0;m5=isinf(z);h=~m3&~m5;
    a=cols(m3);b=cols(m5);v=cols(h);z=z(h);
    for g=1:numel(opp)
        x=S{opp(g),r};u=x(:,2).*x(:,1).^3;
        if ~isempty(a),D(g,a)=sum(u);end
        if ~isempty(b),D(g,b)=x(:,2)'*(x(:,1).^5);end
        if ~isempty(v)
            if numel(z)>24,D(g,v)=fj_kernel(x,z);
            else,D(g,v)=u'*min(x(:,1).^2,z);end
        end
    end
end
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
    pick=loc(k);[rows,~,values]=find(R(:,k));tot=D(:,rows)*values;
    assert(abs(tot(pick)-1)<1e-8)
    [~,j0]=max(tot);tot(pick)=0;
    ix=loc;ix(k)=[];
    u=max([0;tot(ix(:))]);assert(abs(u-d.U)<1e-8*max(1,u))
    if d.status>0,assert(max(tot)<1-1e-9 && opp(j0)==j),end
    if d.status<0,assert(v>1+1e-8),end
    T(k,:)=[j d.status d.L d.U v u max(tot) opp(j0) tests];
end
end
