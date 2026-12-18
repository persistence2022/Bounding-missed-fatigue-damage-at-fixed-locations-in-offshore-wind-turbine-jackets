function fj_product(c,selector)
if nargin<2,selector="";end
if selector=="test",example(c);return,end
if selector=="demo",c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');names=["pilot_D","pilot_I"];
elseif selector=="",names=["X","R_D","R_I","W_D","W_I","T_D","T_I"];
else,names=selector;end
for name=names
    [S,~,d,G]=fj_restore(c,name);id=G.active(:);
    out=fullfile(d.dest,'product');B=fj_bank(S(id,:));m=size(S,2);
    table0=readmatrix(fullfile(d.dest,'shared','status.csv'),'NumHeaderLines',1);
    assert(isequal(table0(:,1),id));
    rows=[];tree=[];cert=[];scales=[];record=[];law=[];proof=[];smooth=[];tic0=tic;
    for k=1:numel(id)
        pos=id(k);state=table0(k,2);
        if state==1
            rows=[rows;pos state 1 0 0 NaN table0(k,5) 0 0 0 0];continue
        end
        order=[1:k-1 k+1:numel(id) k];start=tic;
        D=fj_product_search(B(order,:),pos,c.margin);
        scales=[scales;repmat(pos,m,1) (1:m)' D.scale];
        w=D.weights;if ~isempty(w),w(:,3)=id(order(w(:,3)));end
        tree=[tree;D.tree];cert=[cert;w];
        st=D.summary(1);
        if st==1
            [p0,detail,W]=confirm(S,pos,D.exposure,D.law,c.margin);
            assert(p0(5)<1-1e-9)
            proof=[proof;p0];smooth=[smooth;detail];
            record=[record;repmat(pos,size(D.exposure,1),1) D.exposure];
            law=[law;repmat(pos,size(W,1),1) W];
            st=2;
        end
        dur=toc(start);
        rows=[rows;pos state st D.summary(2:end) dur];
        fprintf('%s target %d. Status %d. Nodes %d. Leaves %d. Lower %.9g. Trials %.9g. %.3f s.\n',name,pos,st,D.summary(2:5),dur)
    end
    fj_csv(out,'status',rows,'position sharp product nodes leaves lower trial_upper evaluations pending LP_relaxations seconds')
    fj_csv(out,'scales',scales,'position slot axis_scale')
    fj_csv(out,'tree',tree,'position node parent side first second ray flag lower upper evaluations lp_steps')
    fj_csv(out,'certificate',cert,'position node opponent fraction')
    fj_csv(out,'exposure',record,'position slot weight')
    fj_csv(out,'law',law,'position squared_knee coefficient finite_knee_squared finite_coefficient')
    fj_csv(out,'winner',proof,'position terms peak runner ratio first_smooth_exponent first_smooth_ratio')
    fj_csv(out,'smooth',smooth,'position exponent peak runner ratio')
    fprintf('Product law %s. Single %d, added %d, excluded %d, undecided %d. %.2f s.\n',name,...
        sum(rows(:,3)==1),sum(rows(:,3)==2),sum(rows(:,3)==-1),sum(rows(:,3)==0),toc(tic0))
    clear S G B
end
end
function [p0,detail,L]=confirm(S,pos,W,L,tol)
n=size(S,1);U=S(:,W(:,1));lo=Inf;hi=0;
for i=1:numel(U)
    s=U{i};if isempty(s),continue,end
    lo=min(lo,min(s(:,1).^2));hi=max(hi,max(s(:,1).^2));
end
assert(lo>0 && hi>=lo)
z=L(:,1);c=L(:,2);j=z==0;z(j)=lo/2;c(j)=c(j)/(lo/2);z(isinf(z))=2*hi;
L=[L z c];x=zeros(n,1);y=x;
for i=1:n
    for k=1:size(W,1)
        s=U{i,k};
        x(i)=x(i)+W(k,2)*(L(:,2)'*fj_law(s,L(:,1)));
        y(i)=y(i)+W(k,2)*(c'*fj_law(s,z));
    end
end
assert(max(abs(x-y))/x(pos)<1e-9)
p=x(pos);x(pos)=0;[q,k]=max(x);p0=[pos numel(z) p k q/p NaN NaN];
detail=[];
for t=2.^(0:14)
    value=zeros(n,1);
    for i=1:n
        for k=1:size(W,1)
            s=U{i,k};a=s(:,1).^2;v=s(:,2).*s(:,1).^3;
            small=min(a,z');ratio=small./max(a,z');
            value(i)=value(i)+W(k,2)*(v'*(small./(1+ratio.^t).^(1/t))*c);
        end
    end
    peak=value(pos);value(pos)=0;[runner,j]=max(value);
    detail=[detail;pos t peak j runner/peak];
    if runner/peak<1-tol,p0(6:7)=[t runner/peak];break,end
end
end
function example(c)
D=cat(3,[-2 4;1 4;0 0],[4 1;4 -2;0 0]);A=[1 1;8 32];S=cell(3,2);N=[];Q=zeros(3,10,2);
for r=1:2
    q=round(24*D(:,:,r)/A);q=q-min(q,[],1)+1;
    assert(isequal((q-q(3,:))*A,24*D(:,:,r))&&all(q>0,'all'))
    for i=1:3
        p=repelem([1;2],q(i,:)');y=zeros(2*numel(p)+1,1);y(2:2:end)=p;
        [Q(i,:,r),s]=fj_range(y);S{i,r}=s;
        assert(isequal(accumarray(s(:,1),s(:,2),[2 1]),q(i,:)'))
    end
    N=[N;repmat(r,3,1) (1:3)' q];
end
G=fj_support(S,(1:3)',Q,c.margin);assert(ismember(3,G.strict))
R=fj_product_search(fj_bank(S),3,c.margin);assert(R.summary(1)==-1 && R.summary(3)>=2)
out=fullfile(c.record,'analytic','product');
fj_csv(out,'integer',N,'record position small large')
fj_csv(out,'tree',R.tree,'position node parent side first second ray flag lower upper evaluations lp_steps')
fj_csv(out,'certificate',R.weights,'position node opponent fraction')
fj_csv(out,'witness',G.witness,'position slot squared_knee p value coefficient')
v=(1:4)';A=(v.^3).*min(v.^2,(v.^2)');Y=[8*eye(4)-1;2*ones(1,4);zeros(1,4)];
N=round((7560*Y)/A);N=N-min(N,[],1)+1;
S=cell(5,1);for i=1:5,S{i}=[v N(i,:)'];end
R=fj_product_search(fj_bank(S),5,c.margin);
assert(R.summary(1)==1)
[p,detail]=confirm(S,5,R.exposure,R.law,c.margin);
assert(p(5)<1-1e-8)
fj_csv(out,'positive',detail,'position exponent peak runner ratio')
fprintf('Product fixtures. Rank-one exclusion and a positive common-law witness passed.\n')
end
