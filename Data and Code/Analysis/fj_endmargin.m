function [out,active]=fj_endmargin(S,Y,w,g,e)
x=Y(:,e);[top,i]=max(x);own=ceil(i/g);key=ceil((1:numel(x))'/g);in=key==own;
outside=find(~in);[sec,k]=max(x(outside));other=outside(k);
assert(sec>0 && top>=sec && all(x>=0))
p=[5 3];b=tanh(log(top/sec)./(2*p));cap=b(2);
active=find((in&x>=top*(1-cap)^2*(1-1e-12)) | (~in&x*(1+cap)^5>=top*(1-cap)^5*(1-1e-12)));
assert(ismember(i,active) && ismember(other,active))
B=cell(numel(active),1);
if e<3
    z=10.^(16.13-[12.48,12.18]);
    for j=1:length(active),B{j}=fj_annual_bank(S(active(j),:),w);end
end
s0=find(in(active));s1=find(~in(active));
lo=0;hi=cap;
[g0,~,~,~]=test(0);[gl,~,~,~]=test(b(1));[gu,~,~,~]=test(b(2));
assert(g0<=1e-9 && gl<=1e-9 && gu>=-1e-9)
if top>sec
    for t=1:42
        m=(lo+hi)/2;gap=test(m);
        if gap>0,hi=m;else,lo=m;end
    end
end
[gap,ia,ib,peak]=test(hi);
assert(abs(gap)<1e-8 && hi-lo<1e-10 && hi>=b(1)-1e-9)
out=[e i other top sec own ceil(other/g) b lo hi ia ib ceil(ib/g) peak gap numel(s0) numel(s1)];
    function [margin,a0,a1,val]=test(d)
        l=1-d;u=1+d;
        if e==3
            s=x(active);s(s0)=s(s0)*l^3;s(s1)=s(s1)*u^3;
        else
            s=zeros(length(active),1);mult=u*ones(size(s));mult(s0)=l;
            for jj=1:length(active)
                v=mult(jj);s(jj)=v^5*fj_get(B{jj},z(e)/v^2)/10^16.13;
            end
        end
        [val,ka]=max(s(s0));[pay,kb]=max(s(s1));
        margin=(pay-val)/top;a0=active(s0(ka));a1=active(s1(kb));
    end
end
