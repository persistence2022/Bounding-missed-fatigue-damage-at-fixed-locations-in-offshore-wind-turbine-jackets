function fj_priority(c,selector)
if nargin<2,selector="";end
if selector=="test",examples();return,end
demo=selector=="demo";assert(demo||selector=="")
if demo,folder="results/checks/allshares/reduced/";out=fullfile(c.record,'priority','reduced');
else,folder="results/mapping/allshares/";out=fullfile(c.out,'mapping','priority');end
in=fullfile(c.root,folder);
log=jsondecode(fileread(fullfile(in,"record.json")));
X=fj_rotation_bank(c);assert(strcmpi(log.key,X.key),'Rebuild the joint choices before using them')
source=folder+["cases.csv" "strict.csv" "ties.csv" "weights.csv" "record.json"];
[key,meta]=fj_codekey(c,[source "fj_priority.m" "fj_rotation_bank.m" "fj_codekey.m" "fj_csv.m" "fj_json.m"]);
C=readmatrix(fullfile(in,'cases.csv'),'NumHeaderLines',1);
W=readmatrix(fullfile(in,'strict.csv'),'NumHeaderLines',1);
B=readmatrix(fullfile(in,'ties.csv'),'NumHeaderLines',1);
alloc=readmatrix(fullfile(in,'weights.csv'),'NumHeaderLines',1);
alloc=alloc(alloc(:,1)==2,2:end);assert(isequal(alloc(:,1),C(:,1)))
s=C(:,11);g=C(:,3);p=C(:,4);i=C(:,5);j=C(:,6);
keep=s==1;tie=s==2;yes=s>0;h=256./g;old=mod(j-1,h)==p;retain=i==j;
assert(all(isfinite(C),'all')&&all(isfinite(W),'all')&&all(ismember(s,[0 1 2])))
assert(isequal(C(:,1),(1:height(C))')&&height(C)==log.cases&&height(W)==log.strict_points)
assert(all(mod(i-1,h)==p&mod(j-1,h/2)==mod(p,h/2))&&all(C(:,16)<=C(:,17)))
assert(isequal(tie,yes&old&~retain)&&isequal(sort(B(:,1)),find(tie)))
assert(isequal(sortrows(W(:,1:2)),[repelem(find(keep&~retain),2) repmat([1;2],nnz(keep&~retain),1)]))
assert(all(C(:,9)==double(C(:,7)==52)-double(C(:,8)==52)))
assert(all(W(:,3)>2e-9)&&all(W(:,7)<=W(:,8)))
assert(all(W(:,9:end)>=0,'all')&&max(abs(sum(reshape(W(:,9:end)',3,[]),1)-1))<1e-11)
assert(all(C(tie,16)>0|C(tie,17)<0))
fj_csv(out,'admission',[C(:,1:6) old retain C(:,9) s yes keep],...
    'case_id law grid offset coarse_id fine_id old identical change status arbitrary fixed')
tgs=unique(C(:,2:4),'rows');P=[];T=[];H=[];Y=[];M=[];O=[];
for a=0:1
    valid=keep|(a==1&tie);
    for t=1:height(tgs)
        mask=all(C(:,2:4)==tgs(t,:),2)&valid;
        P=[P;tgs(t,:) a measure(C(mask,:),W)];
    end
    for n=[unique(g)' 0]
        v=P((P(:,2)==n|n==0)&P(:,4)==a,:);
        T=[T;n a height(v) sum(v(:,5:7),1) flags(v(:,8:9)) flags(v(:,10:11))];
    end
    if demo,continue,end
    for n=[8 16 32]
        for k=0:256/n-1
            mask=valid&g==n&p==k;
            H=[H;n k a measure(C(mask,:),W)];
        end
    end
    for k=0:31
        mask=valid&p==mod(k,h);
        q=measure(C(mask,:),W);
        Y=[Y;k k*360/256 mod(k,4) a q];
    end
end
head="pairs tied identical leave enter increase decrease increase_lo increase_hi increase_id increase_side increase_cap absolute_lo absolute_hi absolute_id absolute_side absolute_cap decrease_lo decrease_hi decrease_id decrease_side";
fj_csv(out,'grids',P,"law grid offset arbitrary "+head)
fj_csv(out,'summary',T,['grid arbitrary settings pairs tied identical neither_end leave_only enter_only both_end ' ...
    'neither_sign up_only down_only both_sign'])
disp(T)
L=[];eps0=2e-9;
for n=find(keep&C(:,9)==1)'
    k=C(n,2);u=alloc(n,2:end)';U=X.peak{k};
    y=[i(n) j(n)];lead=zeros(1,2);gain=lead;
    for v=1:2
        step=h(n)/v;ids=(mod(p(n),step)+1:step:60*256)';
        assert(X.exact(y(v))&&ismember(y(v),ids))
        gain(v)=X.I(y(v),:,k)*u;
        rival=max(X.I(ids(ids~=y(v)),:,k)*u);
        lead(v)=1-rival/gain(v)-eps0;
    end
    d0=(X.D(i(n),:,k)-X.D(j(n),:,k))*u;
    pk=[max(U.v*u) max(U.u*u)];a0=d0./fliplr(pk)+[-eps0 eps0];eta=min(lead);
    assert(eta>0&&d0>0&&a0(1)>0&&a0(1)<=a0(2))
    L=[L;n C(n,2:6) lead eta eta/(2-eta) gain pk a0 u'];
end
labels="id law grid offset coarse_id fine_id coarse_gap fine_gap gap radius I_coarse I_fine peak_lo peak_hi increase_lo increase_hi "+join("w"+string(1:33),' ');
fj_csv(out,'leads',L,labels)
if ~demo
    assert(height(P)==336&&height(H)==112&&height(Y)==64)
    fj_csv(out,'steps',H,"grid offset arbitrary "+head)
    fj_csv(out,'origins',Y,"start degrees terminal arbitrary "+head)
    fixed=Y(Y(:,4)==0,:);ind=Y(Y(:,4)==1,:);
    assert(isequal(fixed(:,1),(0:31)')&&isequal(ind(:,1),fixed(:,1)))
    starts=[];
    for k=0:31
        ok=mod(k,256./L(:,3))==L(:,4);
        assert(any(ok)==logical(fixed(k+1,8)))
        if ~any(ok),continue,end
        a0=L(ok,:);[~,pick]=max(a0(:,9));
        starts=[starts;k a0(pick,:)];
    end
    fj_csv(out,'robust',starts,"start "+labels)
    for r=0:2
        for k=0:31
            z=mod(k+(-r:r),32)+1;
            M=[M;k r all(fixed(z,8)==0) max(fixed(z,[12 13 17 18]),[],1) max(ind(z,12:13),[],1)];
        end
    end
    fj_csv(out,'index_error',M,['start radius no_exit increase_lo increase_hi absolute_lo absolute_hi ' ...
        'arbitrary_lo arbitrary_hi'])
    [upper,t]=min(fixed(:,13));other=fixed(:,1)~=t-1;gap=min(fixed(other,12))-upper;
    assert(gap>0,'No unique optimum certified by this comparison.')
    for k=1:32
        a=fixed(k,:);
        for b=1:2
            rr=a(14+5*(b-1):15+5*(b-1));
            if rr(1)==0,continue,end
            ww=W(all(W(:,1:2)==rr,2),:);assert(height(ww)==1)
            O=[O;k-1 b C(rr(1),2:9) ww];
        end
    end
    fj_csv(out,'witnesses',O,"start metric law grid offset coarse_id fine_id end_before end_after change id side lead numerator lower_D upper_D change_lo change_hi "+join("w"+string(1:33),' '))
    comp=mod(t-1+16,32);pick0=fixed(comp+1,14:15);w=W(all(W(:,1:2)==pick0,2),:);
    assert(height(w)==1);law=C(pick0(1),2);U=X.peak{law};u=w(9:end)';
    pk=[max(U.v*u) max(U.u*u)];assert(pk(1)>0&&pk(2)>=pk(1))
    A=[];
    for k=[comp t-1]
        previous=0;lastId=0;
        for n=2.^(3:6)
            step=256/n;ph=mod(k,step);ids=(ph+1:step:60*256)';
            [score,z]=sort(X.I(ids,:,law)*u,'descend');pt=ids(z(1));
            spread=1-score(2)/score(1);assert(X.exact(pt)&&spread>1e-10)
            value=X.D(pt,:,law)*u;
            loss=1-value./pk+[-2e-9 2e-9];
            if n==8||pt==lastId,inc=[0 0];else,inc=sort((previous-value)./pk)+[-2e-9 2e-9];end
            A=[A;k law pick0 n ph pt ceil(pt/256) mod(pt-1,256)*360/256 ...
                spread score(1) value pk loss inc n>8];
            previous=value;lastId=pt;
        end
    end
    assert(isequal(A(2:4,2:end-3),A(6:8,2:end-3)))
    fj_csv(out,'paired',A,['start law id side grid offset id256 member_end degrees relative_lead I D ' ...
        'peak_lo peak_hi loss_lo loss_hi increment_lo increment_hi has_previous'])
    fprintf('Origin %d, competitor lower bound minus upper bound %.12g. Matched start %d.\n',t-1,gap,comp)
end
fj_json(fullfile(out,'record.json'),struct('key',key,'inputs',meta,'bank',X.key,'reduced',demo,...
    'cases',height(C),'old_changes',nnz(tie),'order_invariant_pairs',nnz(keep),...
    'configurations',height(tgs),'resolved_exits',height(L),'chains',height(Y)/2,'witnesses',height(O)))
end

function f=flags(S)
x=S(:,1)+2*S(:,2);
f=[nnz(x==0) nnz(x==1) nnz(x==2) nnz(x==3)];
end

function row=measure(Z,W)
assert(~isempty(Z))
w=W(ismember(W(:,1),Z(:,1)),:);t=Z(Z(:,11)==2,:);
id=[0 0;w(:,1:2);t(:,1) zeros(height(t),1)];
a=[0 0;w(:,7:8);t(:,16:17)];lo=a(:,1);hi=a(:,2);
u=Z(:,17);l=Z(:,16);
[up,pu]=max(lo);[down,pd]=max(-hi);[top,pt]=max([lo;-hi]);pt=mod(pt-1,height(a))+1;
[cap,cu]=max(u);[bot,~]=max(-l);[dist,d0]=max([u;-l]);d0=mod(d0-1,height(Z))+1;
assert((up>0)==(cap>0)&&(down>0)==(bot>0))
assert(up<=max(cap,0)+1e-12&&down<=max(bot,0)+1e-12)
inc=Z(cu,1);if cap<=0,inc=0;end
ab=Z(d0,1);if dist<=0,ab=0;end
row=[height(Z) height(t) nnz(Z(:,5)==Z(:,6)) any(Z(:,9)==1) any(Z(:,9)==-1) up>0 down>0 ...
    up max(0,cap) id(pu,:) inc top max(0,dist) id(pt,:) ab down max(0,bot) id(pd,:)];
end

function examples()
C=[1 2];F=1:3;
for s=[5 5 3;5 4 6;5 5 5;4 5 4]'
    for p=perms(1:3)'
        win=@(a)p(find(ismember(p,a)&s(p)==max(s(a)),1));
        b=win(F);if ismember(b,C),assert(win(C)==b),end
    end
end
z=zeros(3,17);z(:,1)=(1:3)';z(:,5)=1;z(:,6)=[1;2;3];z(:,9)=[0;1;-1];z(:,11)=[1;2;1];
z(:,16:17)=[0 0;.65 .7;-.52 -.46];w=[3 1 zeros(1,4) -.51 -.49];
a=measure(z(z(:,11)==1,:),w);b=measure(z,w);
assert(isequal(a(4:9),[0 1 0 1 0 0])&&isequal(b(4:9),[1 1 1 1 .65 .7]))
assert(isequal(a(13:14),[.49 .52])&&isequal(b(13:14),[.65 .7]))
assert(isequal(flags([0 0;1 0;0 1;1 1;1 1]),[1 1 1 2]))
eta=1-9/10;t=eta/(2-eta);
assert(abs(10*(1-t)-9*(1+t))<1e-12&&10*(1-t/2)>9*(1+t/2))
fprintf('Priority and signed bound checks passed.\n')
end
