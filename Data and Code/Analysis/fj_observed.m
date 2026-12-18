function fj_observed(c,selector)
if nargin<2,selector="";end
if selector=="demo",fj_sensor_demo(c);return,end
src=fullfile(c.data,'observation');dest=fullfile(c.out,'observation');base=fullfile(c.cache,'blocks');
if ~isfolder(base),mkdir(base);end
fixture=selector=="route";
if fixture
    src=fullfile(c.cache,'validation','sensor_inputs');dest=fullfile(c.cache,'validation','sensor_result');
    fj_sensor_fixture(src);
end
blockRoot=fullfile(fileparts(c.root),'Supplement','inputs','observation');
if fixture,blockRoot=src;end
meta=jsondecode(fileread(fullfile(src,'manifest.json')));
if fixture,assert(meta.synthetic);else,assert(strcmp(meta.md5,'2692aba2ab88527f766d466da7716cd0')),end
T=readtable(fullfile(src,'blocks.csv'),'TextType','string','VariableNamingRule','preserve');
n=height(T);assert(n==meta.records && numel(unique(T.pair_hash))==n && isequal(T.block,(1:n)'))
assert(all(T.length==120000)&&all(T.gap_to_prior_s(2:end)>=0))
names=unique(T.chunk,'stable');m=length(names);assert(m==meta.groups)
dep=["parameters.json","fj_config.m","fj_observed.m","fj_sensor_test.m","fj_hull.m",...
    "fj_prefix.m","fj_rank.m","fj_cover.m","fj_game.m","fj_kernel.m","fj_packed.m",...
    "fj_value.m","fj_compare.m","fj_row.m","fj_bank.m","fj_get.m","fj_separate.m",...
    "fj_codekey.m","fj_hash.m","fj_json.m","fj_csv.m",...
    "inputs/observation/blocks.csv","inputs/observation/manifest.json"];
if fixture,dep=[dep(1:end-2),"fj_sensor_fixture.m"];end
[code,details]=fj_codekey(c,dep);
g=c.grid;V=zeros(g,2,n);r0=[];record=[];inc=[];clock=zeros(n,4);
ids=strings(m,1);book=strings(m,1);skip=0;
for j=1:m
    ix=find(T.chunk==names(j));k=length(ix);
    assert(k<=8 && all(diff(ix)==1))
    key=fj_hash(strjoin([code;T.sha256(ix);names(j)],"|"),"text");ids(j)=key;
    p=fullfile(base,key+".mat");o=fullfile(dest,'groups',names(j));
    cached=false;
    for l=ix'
        assert(fj_hash(fullfile(blockRoot,T.path(l)))==T.sha256(l))
    end
    if isfile(p)&&isfile(p+".json")
        h=jsondecode(fileread(p+".json"));
        if string(h.key)==key&&string(h.sha256)==fj_hash(p)
            check=true;
            for b=1:numel(h.files)
                f=fullfile(o,h.files{b});check=check&&isfile(f)&&fj_hash(f)==string(h.hash{b});
            end
            if check
                a=load(p,'result','stamp','timecheck');assert(a.stamp==key)
                result=a.result;timecheck=a.timecheck;cached=true;skip=skip+1;
            end
        end
    end
    if ~cached
        X=cell(k,1);timecheck=zeros(k,4);
        for l=1:k
            f=fullfile(blockRoot,T.path(ix(l)));z=read0(f);t=z(:,1);
            X{l}=z(:,2:3);
            err=abs(t-t(1)-(0:119999)'/200);tol=max(.0001,2*double(eps(single(t))));
            assert(all(diff(t)>0)&&all(err<=tol)&&all(std(X{l})>0))
            timecheck(l,:)=[ix(l) min(diff(t)) max(diff(t)) max(err)];
        end
        result=fj_sensor_test(X,g,c.margin,o);stamp=key;
        save(p,'result','stamp','timecheck','-v7')
        list=dir(o);list=list(~[list.isdir]);files=string({list.name});hash=strings(size(files));
        for l=1:numel(files),hash(l)=fj_hash(fullfile(o,files(l)));end
        fj_json(p+".json",struct('key',key,'sha256',fj_hash(p),'files',files,'hash',hash))
    end
    book(j)=fj_hash(p);clock(ix,:)=timecheck;
    V(:,:,ix)=permute(reshape(result.raw(:,5:6),g,k,2),[1,3,2]);
    H=result.meta;
    r0=[r0;j ix(1) ix(end) k H.calls H.complete H.full H.remaining numel(H.eligible) numel(H.strict) ...
        numel(H.unresolved) H.wrong H.audit H.checked_initial H.checked_membership H.coarse H.performance];
    v=result.block;record=[record;repmat(j,size(v,1),1) ix(v(:,1)) v(:,2:end)];
    for pos=H.eligible'
        inc=[inc;j pos (pos-1)*360/g ismember(pos,H.strict)];
    end
    fprintf('Sensor group %d/%d. %d blocks, queries %d/%d, strict %d, unresolved %d, reused %d.\n',...
        j,m,k,H.calls(3),H.complete,numel(H.strict),numel(H.unresolved),cached)
end
assert(size(record,1)==2*n&&all(clock(:,1)==(1:n)'))
A=mean(V,3);all0=[(1:g)' (0:g-1)'*360/g A];sub=(1:g/8:g/2)';theta=(0:g/2-1)'*360/g;
overview=[];chunks=[];
for j=0:m
    ix=1:n;if j>0,ix=find(T.chunk==names(j));end
    for l=1:2
        y=reshape(V(1:g/2,l,ix),g/2,[]);avg=mean(y,2);
        [a,i]=max(avg);[b,x]=max(avg(sub));f=mean(max(y,[],1));
        chunks=[chunks;j l*2+1 numel(ix) i theta(i) a sub(x) theta(sub(x)) b 1-b/a f f/a ...
            nnz(avg>=a*(1-1e-10))];
        if j==0
            r=record(record(:,3)==l*2+1,:);
            overview=[overview;l*2+1 i theta(i) a f 1-b/a numel(unique(r(:,4))) prctile(r(:,9),[0 25 50 75 95 100])];
        end
    end
end
fj_csv(dest,'clock',clock,'block dt_min dt_max max_clock_error_s')
fj_csv(dest,'chunks',table((1:m)',names,ids,book,'VariableNames',{'group_id','chunk','key','hash'}))
fj_csv(dest,'cost',r0,'group_id first last records single mixed shape unique_projections all_projections direct_remaining eligible strict unresolved wrong ratio3 ratio5 direct_error prefix_ratio shape_ratio checked_initial checked_membership floor ceiling target screen_s support_s verification_s')
fj_csv(dest,'eligible',inc,'group_id class angle_deg strict')
fj_csv(dest,'records',record,'group_id block order position angle_deg peak eight_position eight_angle_deg loss')
fj_csv(dest,'fixed',all0,'position angle_deg M3 M5')
fj_csv(dest,'pooled',chunks,'group_id order n position angle_deg peak eight_position eight_angle_deg eight_peak loss moving ratio tied_classes')
fj_csv(dest,'summary',overview,'order position angle_deg fixed moving loss classes min q25 q50 q75 q95 max')
fj_json(fullfile(dest,'checks.json'),struct('code',code,'details',details,'reused',skip,'groups',m,'blocks',n,...
    'angle_grid',g,'wrong',sum(r0(:,14)),'computed',sum(r0(:,7)),'distinct',sum(r0(:,8)),...
    'max_ratios',max(r0(:,15:19),[],1),'knots',sum(r0(:,20:21),1),'summary',overview))
end
function z=read0(p)
f=fopen(p,'rb','ieee-le');assert(f>0);cl=onCleanup(@()fclose(f));
z=fread(f,[3 Inf],'single')';assert(isequal(size(z),[120000 3])&&all(isfinite(z),'all'))
end
