function fj_clearance(c,selector)
if nargin<2,selector="";end
if selector=="test",example();return,end
demo=selector=="demo";caps=[0 1 2 5 10 15 20];
if demo
    c.out=fullfile(c.record,'pilot');names="pilot";caps=[0 20];
elseif selector=="",names=["R","T","R08","R09","R89","W"];
else,names=selector;end
for name=names
    timer=tic;v=1:10;
    if name=="R"
        d=fj_cases(c,"R_D");m=fj_local_maps(c);J=m.J;
        Y=zeros(height(J),3,10);jobs=d.jobs;
        for r=1:d.nr
            [q,h,~]=fj_local_count(c,m,d.files(r),1:10,false,d.jobs.record(r),d.jobs.series(r));
            assert(string(h.record)==jobs.record(r) && all(h.variants==1:10))
            Y=Y+d.w(r)*q;
        end
    else
        J=readtable(fullfile(c.out,'local','locations.csv'),'TextType','string');
        if name=="W",src="W";v=7:8;elseif demo,src="pilot";else,src="T";end
        a=load(fullfile(c.out,'local',src,'counts.mat'),'block');b=a.block;
        assert(all(b.variant==v))
        use=true(numel(b.w),1);
        if name=="R08",use=b.jobs.realization==8;
        elseif name=="R09",use=b.jobs.realization==9;
        elseif name=="R89",use=b.jobs.realization>=8;end
        jobs=b.jobs(use,:);w=b.w(use);if ~demo,w=(w/sum(w))*c.year_blocks;end
        jobs.weight=w;jobs.slot=(1:height(jobs))';
        Y=reshape(reshape(b.D(:,:,:,use),[],nnz(use))*w,height(J),3,numel(v));
        clear b a
    end
    if ~demo,assert(abs(sum(jobs.weight)-c.year_blocks)<1e-7);end
    p=readtable(fullfile(c.data,'shell','refinement','points.csv'),'TextType','string');
    order=["A","B","C"];p=p(J.h2,:);lo=1000*p.wall_lo;hi=1000*p.wall_hi;
    assert(all(J.point==p.point) && all(abs(J.wall_lo*1000-lo)<1e-10) && all((lo>=0)==(hi>=0)))
    out=fullfile(c.out,'local','clearance',name);
    allY=reshape(Y,height(J),[]);
    fj_csv(out,'records',jobs)
    fj_csv(out,'scores',[(1:height(J))' reshape(findorder(J.construction),[],1) J.point J.h2 lo hi allY],...
        "position order station index low_mm high_mm "+strjoin(reshape(["air_v";"cp_v";"free_v"]+v,1,[])," "))
    summary=[];weights=[];choices=[];experiments=[];uniform=[];worst=[];frozen=[];
    train=name=="R" || name=="T" || demo;
    if ~train
        frozen=readmatrix(fullfile(c.data,'frozen','clearance','stations.csv'),'NumHeaderLines',1);
        assert(size(frozen,2)==5 && numel(unique(frozen(:,1)))==7)
    end
    for cap=caps
        for mode=1:2
            if mode==1,H=lo;else,H=hi;end
            F=[];U=[];i=0;
            for o=1:3
                j=find(J.construction==order(o));
                for k=1:numel(v)
                    for e=1:3
                        i=i+1;
                        [M,B]=fj_gate_rows(Y(j,e,k),J.point(j),lo(j),H(j),cap);
                        B(:,2)=j(B(:,2));
                        F=[F;M];U=[U;repmat([i o v(k) e],height(B),1),B];
                    end
                end
            end
            assert(i==numel(v)*9 && all(max(F,[],2)==1))
            prefix=[cap mode];idx=(1:height(F))';
            experiments=[experiments;repmat(prefix,height(F),1),idx,U];
            for g=[8 16 32 64]
                period=1024/g;rr=1:period:1024;
                [f0,i0]=min(max(F(:,rr),[],2));
                uniform=[uniform;prefix g f0 i0];
            end
            for h=[.99 .95 .90]
                if train
                    [sel,~,meta]=fj_station_cover(F,h);
                else
                    sel=frozen(frozen(:,1)==cap & frozen(:,2)==mode & frozen(:,3)==h,4)';
                    assert(~isempty(sel));meta=[NaN numel(sel) NaN NaN NaN NaN NaN];
                end
                [stable,target]=max(F(:,sel),[],2);[w0,a0]=min(stable);
                if train
                    assert(abs(w0-meta(3))<1e-10 && meta(4)==a0)
                end
                summary=[summary;prefix h i height(F) train meta(1:2) w0 a0 meta(5:7)];
                choices=[choices;repmat([prefix h],numel(sel),1) sel(:) (sel(:)-1)*360/1024];
                weights=[weights;repmat([prefix h],height(F),1) idx reshape(sel(target),[],1) stable];
                worst=[worst;prefix h w0 U(a0,:)];
            end
        end
    end
    fj_csv(out,'summary',summary,'cap_mm mode minimum_ratio scenarios rows optimized lower_size size recovery limiting_row relaxed_columns strict_columns borderline')
    fj_csv(out,'stations',choices,'cap_mm mode minimum_ratio station angle_deg')
    fj_csv(out,'inequalities',experiments,'cap_mm mode row_id situation construction variant law rule target threshold_mm target_score assured_max assured_readouts')
    fj_csv(out,'scores_retained',weights,'cap_mm mode minimum_ratio row_id station ratio')
    fj_csv(out,'limiting',worst,'cap_mm mode minimum_ratio recovery situation construction variant law rule target threshold_mm target_score assured_max assured_readouts')
    fj_csv(out,'uniform',uniform,'cap_mm mode grid recovery limiting_row')
    fprintf('Clearance %s. %d decisions and %d inequalities. Worst recovery %.8g, %.2f s.\n',name,height(summary),height(experiments),min(summary(:,9)),toc(timer))
end
end
function y=findorder(x)
y=zeros(size(x));y(x=="A")=1;y(x=="B")=2;y(x=="C")=3;assert(all(y>0))
end
function example()
y=[10;8;9;7;4;6];station=[1;2;1;3;3;4];L=[-4;1;3;5;3;7];U=[-1;2;4;6;8;7];
S=logical(dec2bin(1:15,4)-'0');
for cap=[0 2 4.5 7]
    [F,~]=fj_gate_rows(y,station,L,U,cap,4);
    for j=1:height(S)
        select=S(j,:);best=max([0;y(select(station))])/max(y);
        for t=0:63
            g=L+(U-L).*double(bitget(t,1:6))';
            for e=unique([0;g(g>=0 & g<=cap);cap])'
                feasible=g>=e;
                best=min(best,max([0;y(feasible&reshape(select(station),[],1))])/max(y(feasible)));
            end
        end
        assert(abs(best-min(max(F(:,select),[],2)))<1e-12)
    end
end
fprintf('All 60 list and clearance comparisons agree with 64 endpoint assignments.\n')
end
