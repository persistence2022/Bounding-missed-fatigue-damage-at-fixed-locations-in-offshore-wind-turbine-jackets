function [S,X]=fj_design_witness(b,angles)
n=b.n;S=[];X=[];
for l=1:3
    for u=[1 2 3 4]
        f=b.f{u};
        opp=[1 2];if f.path==2,opp=3;end
        q=unique([angles(:,u);f.mid(l)]);
        if u==2,q=unique([q;round([300;310;330;340]*n/360)+1]);end
        for t=opp
            g=b.f{t};T=g.node{l};
            for i=reshape(q,1,[])
                [~,hi,r]=fj_share_ratio(f.v(i,:,l),T);
                [~,j]=min(hi);x=zeros(1,33);x(r(j,:)+3*(0:10))=1;
                S=[S;f.path l u i t g.ids{l}(j)];X=[X;x];
            end
        end
    end
end
[~,z]=unique([S(:,1:2) X],'rows','stable');S=S(z,:);X=X(z,:);
assert(all(sum(reshape(X,[],3,11),2)==1,'all'))
end
