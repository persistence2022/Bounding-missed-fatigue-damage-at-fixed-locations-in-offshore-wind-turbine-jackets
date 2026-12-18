function [T,rows]=fj_curve_bridge(F,G,S,w,proxy)
s=G.pieces;rows=zeros(size(s,1),6);
for i=1:size(s,1)
    l=s(i,1);h=s(i,2);j=s(i,3);B=fj_annual_bank(S(j,:),w);
    z=F.x(F.x>l & F.x<h);
    if l>0,z=[l;z];end
    if isfinite(h),z=[z;h];end
    a=fj_get(B,z)./fj_eval(F,z);
    if l==0,z=[0;z];a=[B.m3/F.m3;a];end
    if isinf(h),z=[z;Inf];a=[a;B.m5/F.m5];end
    [r,k]=min(a);rows(i,:)=[l h j r z(k) numel(z)];
end
if nargin>=5
    for j=G.possible(:)'
        B=fj_annual_bank(S(j,:),w);P=fj_annual_bank(proxy(j,:),w);
        zz=union(F.x(2:end),G.x(2:end));zz=union(zz,P.z);
        z=zz(fj_get(P,zz)>=fj_eval(G,zz)*(1-1e-10));
        if isempty(z),continue,end
        a=fj_get(B,z)./fj_eval(F,z);
        [v,k]=min(a);rows(end+1,:)=[z(k) z(k) j v z(k) numel(z)];
    end
end
[gap,k]=min(rows(:,4));T=[gap sqrt(rows(k,5)) rows(k,3)];
end
