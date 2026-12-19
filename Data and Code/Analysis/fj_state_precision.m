function summary=fj_state_precision(root,out)
inp=fullfile(root,"Analysis","inputs");
r=fullfile(root,"Supplement","results");
load(fullfile(out,'integrals.mat'),'gains','w','V','U')
t=readtable(fullfile(r,'studies','T_I','records.csv'),'TextType','string');
assert(isequal(t.weight,w)&&isequal(t.group,repelem((1:11)',3)))
p=w(1:3:33)/17520;
p=round(p,4);
radius=.00005;
assert(abs(sum(p)-1)<2e-15&&all(p>radius)&&max(abs(w-repelem(p*17520,3)))<1e-9)
F=fj_section(inp);gd=51*64+(1:64);
I=annual('T_I');D=annual('T_D');
assert(max(abs(V(1:16:end,:,1,1)-I(gd,:)),[],'all')<1e-12)
profile=readmatrix(fullfile(r,'readings','profiles','I18','grid_1024.csv'),'NumHeaderLines',1);
assert(isequal(profile(:,1),repelem((1:33)',1024))&&all(profile(:,2)==repmat((0:1023)'*360/1024,33,1)))
X=reshape(profile(:,3:end),1024,33,3,11);
ref=X(1015,:,1,1);
Z36=reshape(permute(X(:,:,1,8:11),[1 4 2 3]),[],33);
Z31=@(i) reshape(permute(U(:,:,1,:,i),[1 4 2 3 5]),[],33);
a=1.00121;e=(a-1)/2;al=sqrt(108/125);
b=a^4/(5*al^4-4*al^5);
K=reshape(I,64,60,33);
high=b*((1+e)*max(K,circshift(K,-1,1))+e*circshift(K,32,1));
other=reshape(high(:,setdiff(1:60,[18 52]),:),[],33);
g36=I(1152,:);
h58=D(2914,:);
DD=D;DD(gd,:)=DD(gd,:)*1.004^5;
DD(2914,:)=[];
cases=cell(9,1);
cases{1}=g36-other;
cases{2}=g36-I(1089:1151,:);
cases{3}=h58-DD;
cases{4}=g36-V(1:16:end,:,1,find(gains==1.0025625));
cases{5}=V(897,:,1,find(gains==1.00275))-g36;
cases{6}=ref-Z31(find(gains==1.003));
cases{7}=V(901,:,1,find(gains==1.0032))-Z36;
cases{8}=ref-other;
allangles=zeros(63*(numel(gains)-1),33);
for i=1:numel(gains)-1
    v=V(1:16:end,:,1,i);
    allangles((i-1)*63+(1:63),:)=v(57,:)-(gains(i+1)/gains(i))^2*v([1:56 58:64],:);
end
cases{9}=allangles;
proof=zeros(numel(cases),7);
for j=1:numel(cases)
    x=states(cases{j});
    [mn,arg]=min(floor_score(x,radius));
    [base,spread]=linears(x);
    proof(j,:)=[j size(x,1) arg base(arg) spread(arg) mn min(base./spread)];
end
assert(min(proof(:,6))>1e-10)
fj_csv(out,"state_margins",proof,'contrast rows critical_row nominal_on_row penalty_slope least_margin sufficient_radius')
u=(0:40)'*radius/40;
test=zeros(numel(u),4);
picks=[5 6 4 7];
statescore=zeros(11,2);
for k=1:4
    x=states(cases{picks(k)});
    [bb,s]=linears(x);
    test(:,k)=min(bb'-u*s',[],2);
    if k<3
        statescore(:,k)=x(proof(picks(k),3),:)';
    end
end
fj_csv(out,"state_radius",[u test],'radius grid_M31 arc_M36 grid_M36 arc_M31')
fj_csv(out,"state_contrasts",[(4:2:24)' p statescore],'hub_ms probability grid_M31 arc_M36')
post=zeros(1,33);
for j=1:33
    a0=fj_binary(fullfile(inp,'response','aligned',t.record(j),'base.outb'),F,false);
    y=fj_direct(a0.X(:,:,52)*1.003,64,57);
    post(j)=y(3);
end
scores=states([D(1152,:);post;h58]);
fj_csv(out,"state_damage",[(4:2:24)' scores'],'hub_ms original after peak')
baseline=scores*p;
assert(all(baseline>0))
loss=100*(1-baseline(1:2)/baseline(3));
assert(max(abs(loss-[74.06225663940471;44.2376867]))<1e-6)
lo=zeros(3,1);hi=lo;
target=[scores(3,:)-scores(1,:);scores(3,:)-scores(2,:);scores(2,:)-scores(1,:)];
for j=1:3
    lo(j)=fzero(@(x)floor_score(target(j,:)-x*scores(3,:),radius),[0 1]);
    hi(j)=fzero(@(x)floor_score(x*scores(3,:)-target(j,:),radius),[0 1]);
end
assert(all(hi>lo&lo>0))
fj_csv(out,"state_loss",[(1:3)' target*p/baseline(3) lo hi],'quantity nominal lower upper')
jj=1;
phi=zeros(2772,11);
for mid=1:11
    sel=setdiff(1:11,mid);top=nchoosek(sel,5);
    for j=1:size(top,1)
        sign0=-ones(1,11);sign0(mid)=0;sign0(top(j,:))=1;
        phi(jj,:)=p'+radius*sign0;
        jj=jj+1;
    end
end
assert(jj==2773&&size(unique(phi,'rows'),1)==2772&&max(abs(sum(phi,2)-1))<2e-15)
d=phi*scores(3,:)';
obj=phi*target'./d;
assert(max(abs([min(obj)' max(obj)']-[lo hi]),[],'all')<1e-12)
fj_csv(out,"state_vertices",[phi obj],'p1 p2 p3 p4 p5 p6 p7 p8 p9 p10 p11 original after reduction')
summary=struct('grid',proof(5,6),'arcs',proof(6,6),'vertices',size(obj,1),'rows',sum(proof(:,2)),'loss_bounds',100*[lo hi]);
disp(summary)
    function z=annual(mode)
        path0=fullfile(r,'studies',mode);
        a1=readmatrix(fullfile(path0,'record_values.csv'),'NumHeaderLines',1);
        assert(size(a1,1)==3840*33)
        ord=sub2ind([3840 33],a1(:,1),a1(:,2));
        assert(isequal(sort(ord),(1:3840*33)'))
        z=zeros(3840,33);z(ord)=a1(:,5);
        assert(all(z>0,'all'))
        loc=readmatrix(fullfile(path0,'locations.csv'),'NumHeaderLines',1);
        assert(isequal(loc([1152 2914],3:4),[6 36;14 58])&&all(loc(gd,2)==52))
    end
    function x=states(c)
        x=17520*(c(:,1:3:end)+c(:,2:3:end)+c(:,3:3:end));
    end
    function [m,s]=linears(x)
        h=sort(x,2);
        m=x*p;s=sum(h(:,7:11),2)-sum(h(:,1:5),2);
    end
    function l=floor_score(x,rr)
        [v0,d0]=linears(x);l=v0-rr*d0;
    end
end
