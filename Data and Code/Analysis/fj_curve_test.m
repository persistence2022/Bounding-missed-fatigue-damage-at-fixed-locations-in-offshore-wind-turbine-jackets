function table_out=fj_curve_test(dest)
if ~isfolder(dest),mkdir(dest);end
state=rng;fin=onCleanup(@()rng(state));rng(1716,'twister');
table_out=zeros(12,9);
for k=1:12
    X=cell(1,3);P=X;
    for r=1:3,X{r}=randn(100,3,2);P{r}=randn(92,3,2);end
    if k==2
        for r=1:3,X{r}(:,1,:)=0;X{r}(:,:,2)=X{r}(:,:,1);end
    end
    [Q,~,S]=fj_exhaust(X,16);[W,~,T]=fj_exhaust(P,16);w=[1 2 3];
    A=fj_curve(S,Q,w);B=fj_curve(S,Q,w,1:4:32);G=fj_curve(T,W,w);
    h=fj_curve_loss(A,B);u=fj_curve_bridge(A,G,S,w,T);
    z=logspace(-6,4,4001)';
    z=union(z,A.pieces(2:end,1));z=union(z,B.pieces(2:end,1));
    Y=zeros(numel(z),32);
    for p=1:32
        for r=1:3,Y(:,p)=Y(:,p)+w(r)*fj_kernel(S{p,r},z);end
    end
    y=max(Y,[],2);bad=max(abs(y./fj_eval(A,z)-1));
    b=max(Y(:,1:4:32),[],2);assert(max(abs(b./fj_eval(B,z)-1))<1e-9)
    gr=min(b./y);assert(gr+1e-9>=h(1) && bad<1e-9 && u(1)<=1+1e-8)
    top=find(any(Y>=y.*(1-1e-10),1));
    assert(all(ismember(top,A.possible)))
    table_out(k,:)=[k 32 A.probed numel(A.possible) size(A.pieces,1) bad h(1) gr u(1)];
end
fprintf('Annual envelope tests, largest error %.8g\n',max(table_out(:,6)))
writematrix(table_out,fullfile(dest,'curve_checks.csv'))
end
