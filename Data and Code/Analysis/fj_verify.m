function t=fj_verify(P,X,Q,book)
if nargin<4,book=[];end
n=size(P.Q,1);nr=size(P.Q,3);assert(isequal(size(Q),size(P.Q)))
Y=sum(Q.*reshape(P.w,1,1,[]),3);[best,h]=max(Y(:,1:5),[],1);
gap=abs(P.peak-best)./max(best,realmin);
exact=Q(P.called,1:5,:);rr=abs(P.Q(P.called,1:5,:)-exact)./max(exact,realmin);
ratio=Q(:,1:2,:)./max(P.B,realmin);
bad=P.coarse | P.shape;ties=any(Y(:,1:5)>=best.*(1-1e-10) & best>0,2);
wrong=nnz(bad & ties);
margin=Inf(n,1);knots=0;maxViolation=0;shapeRatio=0;prefixRatio=0;
for r=1:nr
    list=find(P.coarse & P.B(:,1,r)>0);
    z=P.B(list,2,r)./P.B(list,1,r);
    F=zeros(numel(list),numel(P.C));
    for i=1:numel(P.C),F(:,i)=fj_kernel(P.S{P.C(i),r},z);end
    c=sum(F.*P.q(:,list)',2)./P.B(list,2,r);
    margin(list)=min(c,margin(list));
    if P.rule~="shape",continue,end
    if isempty(book)
        [~,tmp]=fj_direct(X{r},P.g,P.extra);
    else,tmp=book(P.extra,r);end
    old=0;
    for k=1:numel(P.extra)
        j=P.extra(k);v=P.knots{k,r};spec=tmp{k};
        if isempty(spec),continue,end
        h1=ceil(j/P.g);
        if old~=h1
            ss=fj_prefix(P.S(P.ids(4*(h1-1)+(1:4)),r));old=h1;
        end
        [~,~,~,top]=fj_rank(ss,mod(j-1,P.g)*360/P.g,P.B(j,:,r),8);
        y=sort(repelem(spec(:,1),2*spec(:,2)),'descend');
        ref=cumsum(top);ref(end+1:max(numel(y),end))=ref(end);
        prefixRatio=max(prefixRatio,max(cumsum(y)./ref(1:numel(y))));
        x=unique([spec(:,1).^2;v(:,1)]);
        shapeRatio=max(shapeRatio,max(fj_kernel(spec,x)./fj_value(v,x)));
        knots=knots+numel(x);
        if ~P.shape(j),continue,end
        d=zeros(size(v,1),1);
        for i=find(P.q2(:,j)>0)'
            d=d+P.q2(i,j)*fj_kernel(P.S{P.C(i),r},v(:,1));
        end
        margin(j)=min(margin(j),min(d./v(:,2)));
    end
end
ix=P.coarse|P.shape;L=P.L;L(P.shape)=P.L2(P.shape);
m=ix&isfinite(L);if any(m),maxViolation=max(0,max((L(m)-margin(m))./L(m)));end
assert(all(margin(ix)>1+P.tol-1e-8) && maxViolation<1e-8)
assert(wrong==0 && max(gap)<1e-7 && max(rr,[],'all')<1e-7)
assert(max([max(ratio,[],'all') shapeRatio prefixRatio])<=1+1e-8)
t=struct('best',best,'id',h,'annual_error',gap,'wrong',wrong,'queried_error',max(rr,[],'all'),...
    'power',max(ratio,[],[1,3]),'prefix',prefixRatio,'shape',shapeRatio,'knots',knots,...
    'margin',margin,'max_violation',maxViolation);
end
