function fj_readings(c,selector)
if nargin<2,selector="";end
if selector=="test",fj_share_test(c);return,end
if selector=="demo",n=128;dest=fullfile(c.record,'reduced','readings');
else
    if selector=="",n=1024;else,n=str2double(selector);end
    dest=fullfile(c.out,'readings',"design_"+n);
end
t0=tic;b=fj_share_bank(c,n);f=b.f;
fj_csv(dest,'enclosures',b.audit,'ring law grid simple_kept joint_kept nominal_deg lower upper_simple upper_joint')
grids=unique([8 16 32 64 128 256 512 n]);grids=grids(grids<=n);m=numel(grids);
t=(0:n-1)'*360/n;joint=zeros(n,4,3);own=joint;off=joint;Z=cell(4,1);
for j=1:4
    rows=zeros(n,11);rows(:,1:2)=[repmat(j,n,1) t];
    for law=1:3
        F=f{j};V=F.v(:,:,law);
        if j==1||j==2
            A=F.hi{law};B=f{3-j}.hi{law};
            o=fj_share_score(V,A);r=min(o,fj_share_score(V,B));
            a=fj_share_score(F.l(:,:,law),A);
        else
            A=f{3}.hi{law};r=fj_share_score(V,A);
            if j==3,o=r;a=fj_share_score(F.l(:,:,law),A);
            else,o=fj_share_score(V,F.hi{law});a=fj_share_score(F.l(:,:,law),F.hi{law});end
        end
        own(:,j,law)=max(0,min(1,o));
        joint(:,j,law)=max(0,min(1,r));off(:,j,law)=max(0,min(1,a));
        rows(:,2+law)=own(:,j,law);rows(:,5+law)=joint(:,j,law);rows(:,8+law)=off(:,j,law);
    end
    Z{j}=rows;
    fprintf('Ring %d of four, elapsed %.2f s.\n',j,toc(t0))
end
fj_csv(dest,'scores',vertcat(Z{:}),...
    'ring angle_deg own_air own_cp own_free all_air all_cp all_free arc_air arc_cp arc_free')
common=min(joint,[],3);intersected=min(own,[],3);robust=min(off,[],3);
plans=cell(6,m);ranks=cell(6,m);angles=zeros(m,4);tips=zeros(m*3,9);tot=0;
for z=1:m
    idx=1:(n/grids(z)):n;
    [best,k]=max(intersected(idx,1:3),[],1);ids=reshape(idx(k),1,[]);
    [h1,s1]=max(common(idx,1:2),[],1);[h1,e1]=max(h1);i1=idx(s1(e1));
    [h4,s4]=max(min(common(idx,[2 4]),[],2));i4=idx(s4);
    angles(z,:)=[ids i4];
    plans(:,z)={ [e1 i1];[1 ids(1);2 ids(2)];[3 ids(3)];[2 i4]; ...
        [e1 i1;3 ids(3)];[1 ids(1);2 ids(2);3 ids(3)] };
    ranks(:,z)={h1;min(best(1:2));best(3);h4;min(h1,best(3));min(best)};
    for j=1:3
        ok=robust(:,j)>=.99;left=0;right=0;i=ids(j);
        while left<n&&ok(mod(i-left-2,n)+1),left=left+1;end
        while right<n&&ok(mod(i+right-1,n)+1),right=right+1;end
        tot=tot+1;tips(tot,:)=[grids(z) j i t(i) best(j) left*360/n right*360/n min(left,right)*360/n ...
            min(robust([i mod(i-2,n)+1],j))];
    end
end
fj_csv(dest,'offset',tips,'grid ring id angle_deg point_lower left_deg right_deg radius_deg adjacent_lower')
[S,X]=fj_design_witness(b,angles);K=size(X,1);
[U,res,peak,reference]=fj_design_upper(c,b,S,X);
[upper,proof,edges]=fj_design_conflict(U,S);
fprintf('Scenario count %d.\n',K)
fj_csv(dest,'proofs',[(1:6)' upper' proof],'plan upper witness_1 witness_2 witness_3 witness_4')
fj_csv(dest,'conflict',edges,'scenario_a scenario_b upper arc')
fj_csv(dest,'resolution',[(1:60)' res],'section I_grid D_grid')
fj_csv(dest,'scenarios',[(1:K)' S peak' reference'],...
    'scenario map law source_ring source_vertex challenger_ring challenger_vertex measured_peak global_vertex')
fj_csv(dest,'weights',[repelem((1:K)',33) repmat((1:33)',K,1) reshape(X',[],1) reshape((X.*b.w)',[],1)],...
    'scenario slot share blocks')
fj_csv(dest,'worst_shared',[(1:60*n)' repelem((1:60)',n) repmat(t,60,1) ...
    min(U(:,S(:,1)==1),[],2) min(U(:,S(:,1)==2),[],2) min(U,[],2)],...
    'arc section start_deg I_upper D_upper joint_upper')
zz=zeros(6*m,9);sites=cell(6,m);t1=0;
for z=1:m
    for j=1:6
        list=plans{j,z};r=list(:,1);idx=list(:,2);L=size(list,1);sec=[18 52 46]';sec=sec(r);
        globalID=(sec-1)*n+idx;
        sites{j,z}=[repmat([grids(z) j],L,1) r sec idx t(idx) globalID];
        if j<=2,valid=S(:,1)==1;elseif j==3,valid=S(:,1)==2;else,valid=true(K,1);end
        shock=U(globalID,:);
        for h=1:L
            for ring=1:4
                F=f{ring};if F.sec~=sec(h),continue,end
                for l=1:3
                    v=S(:,1)==F.path&S(:,2)==l;
                    exact=F.v(idx(h),:,l)*X(v,:)'./peak(v);
                    shock(h,v)=min(shock(h,v),exact+2e-9);
                end
            end
        end
        vv=find(valid);[maxi,sw]=min(max(shock(:,vv),[],1));hi=min(maxi,upper(j));
        lo=ranks{j,z};assert(lo<=hi+1e-9)
        t1=t1+1;zz(t1,:)=[grids(z) j L lo hi upper(j) vv(sw) 1-lo upper(j)-lo];
    end
end
fj_csv(dest,'sets',vertcat(sites{:}),'grid plan ring section vertex angle_deg arc')
fj_csv(dest,'guarantees',zz,'grid plan sites lower fixed_upper best_upper adverse max_loss max_design_gap')
T=[];
for r=[.90 .95 .99]
    for map=1:3
        tests={1:2,3,4:6};k=tests{map};L=sum(upper(k)<r)+1;q=find(cell2mat(ranks(k,end))>=r,1);
        if isempty(q),q=Inf;end
        z0=find(cell2mat(ranks(k,1))>=r,1);if isempty(z0),z0=Inf;end
        assert(L<=q&&L<=z0)
        T=[T;map r L q z0];
    end
end
fj_csv(dest,'minimum',T,'map fraction lower_size guaranteed_size eight_size')
fj_json(fullfile(dest,'method.json'),struct('n',n,'source',fj_codekey(c,...
    ["fj_share_ratio.m","fj_share_score.m","fj_share_bank.m","fj_design_conflict.m","fj_design_upper.m","fj_design_witness.m","fj_readings.m"]),...
    'grid',grids,'counts',K,'map',["I","D","I and D"],'ring',["I18","I52","D46","D52"],...
    'settings',["I one","I two","D one","both one","both two","both three"]))
disp(zz([1:6 end-5:end],1:6));disp(T);
end
