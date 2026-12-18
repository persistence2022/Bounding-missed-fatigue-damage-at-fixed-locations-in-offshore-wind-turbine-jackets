function [rows,sep]=fj_metrics(A,B,g)
[n,s]=size(A);assert(mod(n,g)==0 && all(isfinite(A),'all')&& all(isfinite(B),'all'))
[pa,ia]=max(A,[],1);[pb,ib]=max(B,[],1);assert(min(pa)>0 && min(pb)>0)
seq=(0:s-1)*n;ca=ceil(ia/g);cb=ceil(ib/g);
own=A(ib+seq);back=B(ia+seq);
by=reshape(max(reshape(A,g,[]),[],1),[],s);
endval=by(cb+(0:s-1)*(n/g));
assert(all(pa>=endval) && all(endval>=own))
lost=1-own./pa;section=1-endval./pa;angle=(endval-own)./pa;
assert(max(abs(section+angle-lost))<1e-11)
rows=[ia;ib;pa;pb;pb./pa;own;back;endval;lost;section;angle;...
    ca==cb;ia==ib;double(own>=pa.*(1-1e-10))]';
if nargout>1
    [near,loc]=maxk(A,2,1);[away,code]=maxk(by,2,1);
    sep=[loc(2,:);1-near(2,:)./pa;code(2,:);1-away(2,:)./pa]';
end
end
