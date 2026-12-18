function T=fj_curve_loss(full,short)
x=union(full.x(2:end),short.pieces(2:end,1));
x=union(x,short.x(2));x=union(x,short.x(end));
v=fj_eval(short,x)./fj_eval(full,x);
[a,j]=min(v);z=x(j);
T=[a sqrt(z) full.id(discretize(z,[full.x;Inf])) short.id(discretize(z,[short.x;Inf])) ...
    short.m3/full.m3 short.m5/full.m5];
end
