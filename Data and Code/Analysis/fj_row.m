function pv=fj_row(B,r,z)
l=size(B,1);pv=zeros(1,l);
for i=1:l
    b=B{i,r};if isempty(b),continue,end
    if z==0,pv(i)=b.m3;
    elseif isinf(z),pv(i)=b.m5;
    else,pv(i)=fj_get(b,z);end
end
end
