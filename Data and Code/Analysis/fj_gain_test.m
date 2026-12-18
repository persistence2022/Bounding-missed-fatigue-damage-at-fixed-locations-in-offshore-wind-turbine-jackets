function fj_gain_test(c)
st=rng;finish=onCleanup(@()rng(st));rng(1882,'twister')
n=9;nr=4;S=cell(n,nr);T=S;U=S;
scale=1.3447;w=(1:nr)'/10;
for j=1:n
    for r=1:nr
        x=(1+0.2*rand)*18*randn(82,1);
        [Q(j,:,r),S{j,r}]=fj_range(x);
        [L(j,:,r),T{j,r}]=fj_range(scale*x);
        [M(j,:,r),U{j,r}]=fj_range(x*(1.1+.35*r));
    end
end
G=fj_support(S,1:n,Q);H=fj_support(T,1:n,L);R=fj_support(U,1:n,M);
assert(isequal(G.active,H.active,R.active)&&isequal(G.strict,H.strict,R.strict))
f=fj_retain(S,Q,G.active,[1,5]);g=fj_retain(U,M,R.active,[1,5]);
assert(abs(f.L-g.U)<1e-7)
E=fj_curve(S,Q,w,G.active);out=fullfile(c.record,'analytic','scale');
fj_scope(S,Q,w,G,E,fullfile(out,'range'));
a=fj_gain(T,S,L,Q,H,G,E,w,fullfile(out,'uniform'));
assert(all(abs(a.annual(:,8)/scale-1)<1e-8)&&max(a.annual(:,13))<1e-8)
fj_gain(U,S,M,Q,R,G,E,w,fullfile(out,'strata'));
V=[3:n 1 2];p=U(V,:);q=M(V,:,:);K=fj_support(p,1:n,q);
b=fj_gain(p,S,q,Q,K,G,E,w,fullfile(out,'changed'));
assert(any(b.annual(:,13)>1e-6))
r=fj_minset(S,Q,G,[.98 .9 .83 .8 .76 .65],fullfile(out,'budget'));
assert(all(r(:,7)>0))
fprintf('Common-scale recovery %.5g. Changed-map losses %.7g %.7g %.7g.\n',max(abs(a.annual(:,8)-scale)),b.annual(:,13))
end
