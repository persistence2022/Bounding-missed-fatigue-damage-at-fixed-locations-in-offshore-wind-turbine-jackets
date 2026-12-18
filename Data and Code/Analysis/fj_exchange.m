function fj_exchange(c,selector)
if nargin<2,selector="";end
if selector=="test",fj_exchange_test();return,end
demo=selector=="demo";part=startsWith(selector,"part");
if part,kworker=str2double(extractAfter(selector,4));assert(ismember(kworker,1:4));end
if demo,c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');seq="pilot";
else,seq=["T","W"];end
out=fullfile(c.out,'local','exchange');M=fj_local_maps(c);J=M.J;
[code,dep]=fj_codekey(c,["fj_exchange_count.m","fj_exchange_field.m","fj_range.m","fj_local_maps.m","fj_binary.m"]);
if ~part
    groups=[26;23;33;36;3;6];pairs=nchoosek(2:6,2);
    fj_csv(out,'swaps',[(1:10)' pairs groups(pairs)],'swap first second member_a member_b')
    mc=dec2bin(0:31,5)-'0';
    fj_csv(out,'masks',[(0:31)' fliplr(mc)],'mask M23 M33 M36 M3 M6')
    fj_json(fullfile(out,'dependencies.json'),struct('code',code,'sources',dep,'map',M.mapkey))
end
for tag=seq
    d=fj_cases(c,tag+"_D");arms=8:10;if tag=="W",arms=8;end
    dest=fullfile(out,tag);stats=[];km=strings(d.nr,2);
    if ~part
        y=load(fullfile(c.out,'local',tag,'counts.mat'),'block');b=y.block;[good,ix]=ismember(arms,b.variant);
        assert(all(good)&&isequal(d.jobs.record,b.jobs.record)&&isequal(d.w,b.w))
        agg=zeros(height(J),3,numel(arms),11);paired=zeros(height(J),3,1,11);
    end
    for r=1:d.nr
        if part && (mod(r-1,4)+1~=kworker||~isfile(d.files(r))),continue,end
        name=d.jobs.record(r);series=d.jobs.series(r);
        [a,h,cached]=fj_exchange_count(c,M,code,d.files(r),arms,d.short,name,series);
        fprintf('Exchange %s %d/%d %s %s, %.1f s, reused %d.\n',tag,r,d.nr,series,name,h.seconds,cached)
        if part,continue,end
        f=fullfile(dest,'records');if ~isfolder(f),mkdir(f);end
        path=fullfile(f,series+"_"+name+".mat");save(path,'a','h','-v7')
        km(r,:)=[h.key fj_hash(path)];
        stats=[stats;repmat(r,10,1) h.test repmat([h.probe h.seconds],10,1)];
        Q=cat(4,b.D(:,:,ix,r),a);agg=agg+d.w(r).*Q;
        if tag=="T" && d.jobs.realization(r)==7,paired=paired+(3*d.w(r)).*Q(:,:,1,:);end
    end
    if part,continue,end
    fj_csv(dest,'register',[d.jobs array2table(km,'VariableNames',{'key','mat_hash'})]);
    fj_csv(dest,'loads',stats,'slot swap first second balance mean_error permutation separation force_ratio force_peak_MN moment_ratio moment_peak_MNm sample_error seconds')
    evaluate(dest,J,agg,arms)
    if tag=="T",evaluate(fullfile(out,'R'),J,paired,8);end
end
if part,return,end
if demo,labels="pilot";else,labels=["T","R","W"];end
summary=[];members=[];front=[];samples=[];counter=0;
for g=1:numel(labels)
    src=fullfile(out,labels(g));
    Y=readmatrix(fullfile(src,'guarantee.csv'),'NumHeaderLines',1);
    choices=unique(Y(:,1))';if numel(choices)>1,choices=[choices 0];end
    samples=[samples;repmat(g,height(Y),1) Y];
    for v=choices
        z=Y(v==0|Y(:,1)==v,:);[a,b,f]=scheme(z);
        summary=[summary;repmat([g v],height(a),1) a];members=[members;repmat([g v],height(b),1) b];
        front=[front;repmat([g v],height(f),1) f];counter=counter+size(z,1)/32;
    end
end
if ~demo
    [a,b,f]=scheme(samples(:,2:end));
    summary=[summary;zeros(height(a),2) a];members=[members;zeros(height(b),2) b];front=[front;zeros(height(f),2) f];
end
fj_csv(out,'minimum',summary,'cohort variant target additional optimal_masks recovery_no_extra original_no_extra best_at_minimum')
fj_csv(out,'optimal_masks',members,'cohort variant target additional mask recovery')
fj_csv(out,'frontier',front,'cohort variant mask additional worst nominal')
fprintf('Exchange summary over %g within-cohort comparisons including merged variants.\n',counter)
end
function evaluate(path,J,B,arms)
scores=[];cases=[];pairs=[];locations=[];
for j=1:length(arms)
    for sw=0:10
        locations=[locations;[repmat([arms(j) sw],height(J),1) J.position B(:,:,j,sw+1)]];
    end
    for g=1:3
        letters=["A","B","C"];
        for wall=0:1
            id=find(J.construction==letters(g)&J.wall>=wall);
            for law=1:3
                Y=reshape(B(id,law,j,:),numel(id),11);
                [t,u,p]=fj_exchange_rule(Y,id);k=[arms(j) g wall law];
                scores=[scores;repmat(k,height(t),1) t];cases=[cases;repmat(k,height(u),1) u];
                pairs=[pairs;repmat(k,height(p),1) p];
            end
        end
    end
end
fj_csv(path,'profiles',locations,'variant swap position air cp free')
fj_csv(path,'maxima',cases,'variant sequence wall law swap position maximum original_recovery')
fj_csv(path,'paired',pairs,'variant sequence wall law swap common_site common_recovery original_recovery')
fj_csv(path,'guarantee',scores,'variant sequence wall law mask extra indistinguishable site recovery worst_swap original_recovery original_worst_swap')
end
function [a,b,front]=scheme(z)
w=min(reshape(z(:,9),32,[]),[],2);y=min(reshape(z(:,11),32,[]),[],2);
front=[(0:31)' z(1:32,6) w y];a=[];b=[];
for p=[.99 .95 .90]
    ok=w>=p;k=min(front(ok,2));id=find(front(:,2)==k&ok);
    a=[a;p k numel(id) w(1) y(1) max(w(id))];b=[b;[repmat([p k],numel(id),1) front(id,[1,3])]];
end
end
