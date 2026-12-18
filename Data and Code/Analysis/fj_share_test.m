function fj_share_test(c)
rng(81638,'twister')
T=zeros(6,6);
for k=1:6
    g=1+mod(k,4);n=17;
    if k==6,n=1;end
    A=rand(n,3*g);B=.001+rand(n,3*g);
    if k==3,A=3*B;end
    if k==4,A=0*A;end
    if k==5,A=A-.5;end
    v=dec2base(0:3^g-1,3,g)-'0'+1;X=zeros(3*g,size(v,1));
    for m=1:size(v,1),X(v(m,:)+3*(0:g-1),m)=1;end
    [lo,hi,p]=fj_share_ratio(A,B);
    real=min((A*X)./(B*X),[],2);
    assert(all(lo<=real&real<=hi))
    y=zeros(n,1);
    for l=1:n,j=p(l,:)+3*(0:g-1);y(l)=sum(A(l,j))/sum(B(l,j));end
    assert(all(abs(y-real)<1e-10))
    [r,~]=fj_share_score(A,B);s=min((A*X)./max(B*X,[],1),[],2);
    if k==5
        s=min(min(reshape((A*X)./permute(B*X,[3 2 1]),n,[]),[],2),[],2);
    end
    assert(max(abs(s-r))<1e-8)
    T(k,:)=[k n g max(real-lo) max(hi-real) max(abs(s-r))];
end
fj_csv(fullfile(c.record,'analytic','shares'),'ratios',T,'test rows groups lower_slack upper_slack score_error')
end
