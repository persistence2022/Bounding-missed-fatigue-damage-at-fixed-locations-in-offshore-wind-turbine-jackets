function fj_resample(c,selector)
if nargin<2,selector="";end
if selector=="test",unit(c);return,end
if selector=="demo",resolution=128;dst=fullfile(c.record,'reduced','resampling');
else,resolution=1024;dst=fullfile(c.out,'resampling');end
b=fj_share_bank(c,resolution);coh=fj_cases(c,'T_I');T=load(fullfile(coh.dest,'reference.mat'),'Q');
raw=permute(T.Q(:,3:5,:),[1 3 2]).*b.w;
if selector=="demo"
    seq=1;gg=[8 0];depth=6;
elseif selector==""
    seq=1:3;gg=[8 64 0];depth=[6 7];
else
    seq=str2double(selector);assert(ismember(seq,[1 2 3]));gg=[8 64 0];depth=[6 7];
end
for law=seq
    out=fullfile(dst,"law_"+law);Summary=[];perm=[];pts=[];loads=[];
    for grid=gg
        if grid==0
            a=b.f{1};f=b.f{2};
            P=a.node{law};Q=f.node{law};U=a.hi{law};V=f.hi{law};
            aa=a.theta(a.ids{law});ab=f.theta(f.ids{law});
        else
            Y=raw(1:(64/grid):end,:,law);
            [~,i]=max(sum(Y,2));s=score(Y-Y(i,:));ix=find(s>=-1e-8);
            for j=ix',s(ix)=min(s(ix),score(Y(ix,:)-Y(j,:)));end
            ends=ceil((1:size(Y,1))'/grid);z=s>=-1e-8;
            assert(isequal(unique(ends(z)),[18;52]))
            p=find(z&ends==18);q=find(z&ends==52);P=Y(p,:);Q=Y(q,:);U=P;V=Q;
            aa=mod(p-1,grid)*360/grid;ab=mod(q-1,grid)*360/grid;
        end
        pts=[pts;repmat(grid,numel(aa)+numel(ab),1) [repmat(18,numel(aa),1);repmat(52,numel(ab),1)] ...
            [(1:numel(aa))';(1:numel(ab))'] [aa;ab]];
        for d=depth
            if grid==8&&d>6,continue,end
            [t,order,r]=fj_split_mass(P,Q,U,V,d);
            Summary=[Summary;grid t];perm=[perm;grid d order(:)'];
            loads=[loads;repmat([grid d],size(r,1),1) r];
            fprintf('Law %d grid %d depth %d. M36 %.8f to %.8f (%d buckets). %.2f s.\n',law,grid,d,t(10),t(11),t(5),t(end))
        end
    end
    fj_csv(out,'intervals',Summary,'grid states depth prefix suffix buckets total M36 M31 unclassified M36_lower M36_upper width guard seconds')
    fj_csv(out,'order',perm,strjoin(["grid" "depth" "group_"+string(1:11)]," "))
    fj_csv(out,'anchors',pts,'grid section id angle_deg')
    fj_csv(out,'buckets',loads,'grid depth anchor36 anchor31 prefixes orderings M36 M31 unclassified prefix_mass')
end
end
function v=score(A)
v=sum(max(reshape(A,size(A,1),3,11),[],2),3);
end
function unit(c)
rng(2627685,'twister');t=[];
for example=1:4
    if example==1,P=rand(1,12);Q=rand(1,12);
    elseif example==2,P=rand(4,12);Q=rand(7,12);
    elseif example==3,P=rand(2,12);Q=P;
    else,P=ones(1,12);Q=P;Q(2)=.8;Q(3)=1.2;end
    [x,m]=fj_allocation(4);
    assert(size(x,1)==10000&&sum(m)==27^4)
    y=max(x*P',[],2)-max(x*Q',[],2);
    lo=sum(m(y>1e-8));hi=sum(m(y>=-1e-8));
    for d=1:3
        u=fj_split_mass(P,Q,P,Q,d);assert(u(7)<=lo&&u(6)-u(8)>=hi)
        if example==1||example==4,assert(u(7)==lo&&u(6)-u(8)==hi),end
        t=[t;example d lo hi u(7) u(6)-u(8)];
    end
end
fj_csv(fullfile(c.record,'analytic','resampling'),'exact',t,'example prefix exact_lo exact_hi split_lo split_hi')
end
