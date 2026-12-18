function fj_strict_transfer(c,selector)
if nargin<2,selector="";end
if selector=="test",examples(c);return,end
if selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
    groups=["pilot_D","pilot_I"];
else
    groups=["T_D","T_I";"R_D","R_I";"W_D","W_I";"R_D","W_D";"R_I","W_I"];
    if selector~="",groups=groups(groups(:,1)==selector|groups(:,2)==selector,:);assert(~isempty(groups)),end
end
for t=1:size(groups,1)
    k=groups(t,:);
    [A,QA,d,GA]=fj_restore(c,k(1));[B,QB,f,GB]=fj_restore(c,k(2));
    assert(max(abs(d.w-f.w))<1e-9 && all(d.jobs.group==f.jobs.group))
    compare(A,B,QA,QB,d,f,GA,GB);
    compare(B,A,QB,QA,f,d,GB,GA);
    clear A B QA QB
end
end
function compare(A,B,QA,QB,d,f,GA,GB)
started=tic;out=fullfile(fileparts(fileparts(d.dest)),'pairs',d.name+"_from_"+f.name);
folder=fullfile(out,'strict');m=size(A,2);alpha=.001;
j=jsondecode(fileread(fullfile(out,'comparison.json')));
row=readmatrix(fullfile(out,'point.csv'),'NumHeaderLines',1);
group=d.jobs.group(:);weights=d.w(:);
models=1;if d.name=="T_D" || d.name=="T_I",models=[1 2];end
summary=[];allpairs=[];laws=[];status=[];primal=[];dual=[];ratios=[];cols=[];separate=[];members=[];lead=[];
for model=models
    if model==1,H=eye(m);else,H=aggregate(group,weights);end
    [r,h]=find(H>0);
    cols=[cols;repmat(model,numel(r),1) r h H(sub2ind(size(H),r,h))];
    for e=1:3
        D=reshape(QA(:,e+2,:),[],m)*H;P=reshape(QB(:,e+2,:),[],m)*H;
        [z,w,L,cert,y,cand]=finiteproblem(D,P,GA.active,GB.active,alpha);
        assert(z(1)>=j.lower-1e-7 && z(2)<=1-row(e,10)+1e-7)
        assert(all(cand.state(:,3)~=0),'A conditional winner is not yet classified.')
        summary=[summary;model e z];
        allpairs=add(allpairs,[model e],L);primal=add(primal,[model e],y);
        dual=add(dual,[model e],cert);status=add(status,[model e],cand.state);
        laws=add(laws,[model e],cand.proof);members=add(members,[model e],cand.exclude);
        ratios=add(ratios,[model e],w);
        a=P*w(:,2);b=P*w(:,4);lead=add(lead,[model e],[(1:numel(a))' D*w(:,2) a D*w(:,4) b]);
    end
end
fj_csv(folder,'map',cols,'model slot variable fraction')
fj_csv(folder,'classified',status,'model law field site state lower upper')
fj_csv(folder,'attainment',laws,'model law field site variable weight')
fj_csv(folder,'exclusions',members,'model law field site competitor multiplier')
fj_csv(folder,'bounds',allpairs,'model law i j lower upper')
fj_csv(folder,'witness',primal,'model law i j variable p')
fj_csv(folder,'prices',dual,'model law i j rival multiplier')
fj_csv(folder,'weights',ratios,'model law variable worst vertex mixed')
fj_csv(folder,'scores',lead,'model law site D P Dmixed Pmixed')
header='lower upper i j full_loss vertex_gap mix mixed_loss mixed_gap mixed_best admitted_D admitted_P ties';
fj_csv(folder,'fixed',summary,"model law "+header)
if j.position~=j.target
    id=j.position;target=j.target;
    a=readmatrix(fullfile(out,'universal_witness.csv'),'NumHeaderLines',1);
    a=a(a(:,1)==id & a(:,2)==target,[3 4 7]);
    h=GB.witness(GB.witness(:,1)==id,[2 3 6]);
    assert(~isempty(h) && ~isempty(a))
    U=score(A,B,a);Y=score(A,B,h);
    a(:,3)=a(:,3)/U(id,2);h(:,3)=h(:,3)/Y(id,2);
    U=U/U(id,2);Y=Y/Y(id,2);
    probe=(1-alpha)*U+alpha*Y;
    [peak,q]=max(probe(:,1));margin=gap(probe(:,2),id);
    ratio=U(id,1)/max(U(:,1));assert(abs(ratio-j.lower)<1e-7)
    strict=gap(Y(:,2),id);assert(strict>1e-9 && margin>0 && gap(U(:,2),id)>-1e-9)
    assert(margin>=alpha*strict-1e-10 && probe(id,1)/peak>=j.lower-1e-8)
    u=[j.lower j.upper id target 1-ratio strict alpha 1-probe(id,1)/peak margin q numel(GA.active) numel(GB.active) nnz(U(:,2)>=1-1e-9)];
    separate=[separate;u];
    fj_csv(folder,'spectra',[(1:size(A,1))' U Y probe],'position D P Dstrict Pstrict Dmixed Pmixed')
    fj_csv(folder,'components',[ones(size(a,1),1) a;2*ones(size(h,1),1) h],'source slot z coefficient')
else
    assert(j.lower>1-1e-7)
end
fj_csv(folder,'full',separate,header)
fj_json(fullfile(folder,'check.json'),struct('name',d.name,'chosen',f.name,'tests',size(summary,1),...
    'pairs',size(allpairs,1),'alpha',alpha,'elapsed',toc(started)))
fprintf('Selection %s in %s. %d fixed-law comparisons. %d pairs. Elapsed %.2f s.\n',f.name,d.name,size(summary,1),size(allpairs,1),toc(started))
end
function W=aggregate(g,w)
[~,~,h]=unique(g);n=length(g);W=full(sparse(1:n,h,w,n,max(h)));W=W./sum(W,1);
assert(max(abs(sum(W,1)-1))<1e-10)
end
function y=score(A,B,t)
n=size(A,1);y=zeros(n,2);
for k=1:size(t,1)
    r=t(k,1);z=t(k,2);
    for i=1:n,y(i,:)=y(i,:)+t(k,3)*[fj_law(A{i,r},z) fj_law(B{i,r},z)];end
end
end
function d=gap(x,i)
d=1-max(x([1:i-1 i+1:end]))/x(i);
end
function r=add(r,t,m)
if ~isempty(m),r=[r;repmat(t,size(m,1),1) m];end
end

function [S,W,Y,prices,V,proof]=finiteproblem(D,P,R,Q,alpha)
assert(all(D>0,'all') && all(P>0,'all'))
R=R(:);Q=Q(:);nx=size(D,2);
[a,b,c]=admit(D,R,1);[d,e,f]=admit(P,Q,2);
proof=struct('state',[a;d],'proof',[b;e],'exclude',[c;f]);
assert(all(proof.state(:,3)~=0))
ref=a(a(:,3)>0,2);sel=d(d(:,3)>0,2);
assert(~isempty(sel)&&~isempty(ref))
Y=[];V=[];prices=[];best=Inf;w=[];active=unique([R;Q]);Z=D(active,:)';T=P(Q,:)';
for i=sel'
    prefix=find(Q==i);ix=find(active==i);
    for j=ref'
        jx=find(active==j);
        if i==j || numel(Q)==1
            p0=attain(e,i,nx);
            if i~=j
                [val,h]=min(D(i,:)./D(j,:));p0=zeros(nx,1);p0(h)=1;
            else,val=1;end
            lo=val;mult=[];
            p=(p0.*D(j,:)');p=p/sum(p);z=find(p>0);
            sol=[z p(z)];
        else
            [x,detail]=fj_bridge(Z,T,(1:nx)',ones(nx,1),ix,jx,prefix);
            lo=x(1);val=x(2);sol=detail.p(:,[1 3]);mult=detail.q;
            if ~isempty(mult),mult(:,1)=Q(mult(:,1));end
        end
        assert(abs(val-lo)<1e-7*max(1,val))
        Y=[Y;i j lo val];V=add(V,[i j],sol);prices=add(prices,[i j],mult);
        if val<best
            best=val;u=i;v=j;w=zeros(nx,1);w(sol(:,1))=sol(:,2)./D(j,sol(:,1))';
        end
    end
end
floor0=min(Y(:,3));assert(abs(floor0-best)<1e-7)
w=w/(P(u,:)*w);t=attain(e,u,nx);t=t/(P(u,:)*t);q=(1-alpha)*w+alpha*t;
W=[(1:nx)' w t q];a=D*w;d=D*q;b=P*w;g=P*q;
margin=gap(g,u);strict=gap(P*t,u);
assert(strict>1e-9 && gap(b,u)>-1e-8 && margin>0)
assert(abs(a(u)/max(a)-best)<1e-7 && d(u)/max(d)>=floor0-1e-8)
[~,p]=max(d);
S=[floor0 best u v 1-a(u)/max(a) strict alpha 1-d(u)/max(d) margin p numel(ref) numel(sel) nnz(b>=1-1e-9)];
end
function w=attain(e,i,n)
a=e(e(:,2)==i,:);w=zeros(n,1);w(a(:,3))=a(:,4);
assert(abs(sum(w)-1)<1e-8)
end
function [s,primal,dual]=admit(X,id,branch)
s=[];primal=zeros(0,4);dual=zeros(0,4);m=size(X,2);
for j=id'
    others=id(id~=j);
    if isempty(others)
        v=ones(m,1)/m;lo=0;hi=0;
    else
        [q,lo,v,hi]=fj_game((X(others,:)./X(j,:))');
    end
    st=(hi<1-1e-9)-(lo>1+1e-9);
    s=[s;branch j st lo hi];
    if st==1
        w=v./X(j,:)';w=w/sum(w);ix=find(w>0);
        assert(gap(X*w,j)>1e-9)
        primal=add(primal,[branch j],[ix w(ix)]);
    elseif st==-1
        mask=q>0;dual=add(dual,[branch j],[others(mask) q(mask)]);
    end
end
end
function examples(c)
D=[1 1;1.5 4.5;0.2 0.2];P=[2 1;1 2;.5 .5];id=(1:3)';
[s,weights]=finiteproblem(D,P,id,id,.001);assert(max(abs(s(1:2)-1/3))<1e-8)
assert(s(3)==1 && s(4)==2 && s(9)>0 && s(8)<2/3 && s(8)>.66);
v=aggregate([1;1;2;2],[1;3;1;1]);
assert(isequal(v,[.25 0;.75 0;0 .5;0 .5]))
[t,~,~]=admit([1 2;1 2],[1;2],1);assert(all(t(:,3)==0))
[one,~]=finiteproblem([2;1],[4;2],1,1,.001);assert(one(5)==0 && one(8)==0)
out=fullfile(c.record,'analytic','strict');
fj_csv(out,'two_records',weights,'index limit vertex mixed')
fj_csv(out,'ties',t,'field position status lower upper')
fprintf('Strict choice, grouped masses and tie cases passed.\n')
end
