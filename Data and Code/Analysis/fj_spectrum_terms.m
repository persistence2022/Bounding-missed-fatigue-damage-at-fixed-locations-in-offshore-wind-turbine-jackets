function [b,ledger]=fj_spectrum_terms(x)
[q,S]=fj_range(x);
r=S(:,1);w=S(:,2);r3=r.^3./(10.^[12.48 12.18 12.03]);K=10.^((16.13-[12.48 12.18])/2);
D=[min(r.^5/10^16.13,r3(:,1:2)) r3(:,3)].*w;
h=double(r>=K(1))+double(r>=K(2));
G=[h==0 h==1 h==2]'*D;
total=w'*r;
assert(abs(2*total-sum(abs(diff(x))))<=1e-9*max(1,2*total))
assert(max(abs(sum(G,1)-q(3:5))./max(1e-30,q(3:5)))<1e-9)
b=[var(x,1),sum(w),total,q(1),q(6),q(3:5),G(:)'];
if nargout>1
    m=min(500,floor(r));v=[w,w.*r,w.*r.^3,D];
    ledger=zeros(501,size(v,2));
    for k=1:size(v,2),ledger(:,k)=accumarray(m+1,v(:,k),[501,1]);end
    assert(max(abs(sum(ledger,1)-b([2 3 4 6 7 8]))./max(1e-30,b([2 3 4 6 7 8])))<1e-9)
end
end
