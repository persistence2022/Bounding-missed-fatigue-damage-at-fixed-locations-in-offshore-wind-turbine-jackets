function fj_equal(c,selector)
if nargin<2,selector="";end
selector=string(selector);demo=selector=="demo";M=fj_section(c.data);
if selector=="test"
    rng(2615,'twister');t=[0;1;0];u=randn(1,180)*20;
    d=struct('X',reshape(t*u,3,3,60),'I',t*randn(1,6)*1e6);
    [Y,~,audit]=fj_equal_point(d,M,16);Q=fj_direct(d.X,16);
    e=max(abs(Y-Q(:,3:5)),[],'all')/max(Q(:,3:5),[],'all');
    assert(e<1e-9)
    fj_csv(fullfile(c.record,'analytic','matched'),'pulse',[numel(Y) e max(audit,[],'all')],'entries normed_residual max_check')
    return
end
worker=0;width=1;groups=["T","W","R"];
if demo,c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');groups="pilot";
elseif contains(selector,"/")
    z=str2double(split(selector,"/"));assert(numel(z)==2&&all(z>=1&z==floor(z))&&z(1)<=z(2))
    worker=z(1);width=z(2);groups=["T","W"];
elseif selector~="",assert(any(selector==groups)),groups=selector;
end
cache=fullfile(c.cache,'matched');if ~isfolder(cache),mkdir(cache);end
spec=["fj_equal_point.m","fj_turns.m"];code=fj_codekey(c,spec);
offset=0;
for tag=groups
    d=fj_cases(c,tag+"_D");M0=fj_key(c,d);m=d.nr;n=d.g*60;
    ids=1:m;if worker,ids=ids(mod(ids+offset-1,width)==worker-1);end
    offset=offset+m;
    if ~worker
        y=zeros(n,3,4,m);z=zeros(n,6,m);err=zeros(4,4,m);
        info=d.jobs;roots=strings(m,1);dig=roots;
    end
    for slot=ids
        clk=tic;key=fj_hash(code+"|"+M0.counts(slot),"text");p=fullfile(cache,key);ok=false;
        if isfile(p+".mat")&&isfile(p+".json")
            item=jsondecode(fileread(p+".json"));
            if string(item.key)==key&&string(item.sha256)==fj_hash(p+".mat")
                u=load(p+".mat");assert(u.id==key);Y=u.Y;Z=u.Z;E=u.E;ok=true;
            end
        end
        if ~ok
            raw=fj_binary(d.files(slot),M,d.short);
            [Y,Z,E]=fj_equal_point(raw,M,d.g);clear raw
            id=key;save(p+".mat",'Y','Z','E','id','-v7')
            item=struct('key',key,'source',M0.counts(slot),'sha256',fj_hash(p+".mat"),'code',code);
            fj_json(p+".json",item)
        end
        if ~worker
            y(:,:,:,slot)=Y;z(:,:,slot)=Z;err(:,:,slot)=E;roots(slot)=key;dig(slot)=item.sha256;
        end
        fprintf('RMS %s %02d of %02d saved, reused %d, %.2f s.\n',tag,slot,m,ok,toc(clk))
    end
    if worker,continue,end
    a=fullfile(c.out,'mechanism',tag);out=fullfile(a,'matched');info.key=roots;info.sha256=dig;
    fj_csv(out,'records',info)
    names=["I","K","opposite","A"];lab=reshape(["air";"cp";"free"]+"_"+names,1,[]);
    ix=[repmat((1:n)',m,1) repelem((1:m)',n)];
    fj_csv(out,'samples',[ix reshape(permute(z,[1 3 2]),[],6) reshape(permute(y,[1 4 2 3]),[],12)],...
        strjoin(["position slot sig_D cov_KB gain_I gain_K gain_opposite gain_A",lab]," "))
    fj_csv(out,'audit',[repelem((1:m)',4) repmat((1:4)',m,1) reshape(permute(err,[1 3 2]),[],4)],...
        'slot branch covariance rms cubic scaled_count')
    ref=readmatrix(fullfile(a,'annual.csv'),'NumHeaderLines',1);
    base=reshape(ref(:,26:end),n,3,8);
    annual=sum(y.*reshape(d.w,1,1,1,m),4);
    fj_csv(out,'annual',[(1:n)' reshape(annual,n,12)],strjoin(["position" lab]," "))
    Y0=readmatrix(fullfile(a,'effective.csv'),'NumHeaderLines',1);
    assert(isequal(ix,Y0(:,1:2)))
    rawY=permute(reshape(Y0(:,3:end),n,m,3,8),[1 3 4 2]);
    fields=[1 2 6 7];T=[];q=[];
    for k=1:4
        Q=base(:,:,4);U=base(:,:,fields(k));V=annual(:,:,k);
        given=fj_metrics(Q,U,d.g);matched=fj_metrics(Q,V,d.g);
        for l=1:3
            id=given(l,1);ratio=U(id,l)/Q(id,l);aligned=V(id,l)/Q(id,l);
            reversal=log(1/ratio);ampl=log(aligned/ratio);shape=log(1/aligned);
            assert(abs(reversal-ampl-shape)<1e-10)
            coll=reshape(z(id,:,:),6,m)';
            T=[T;k l id given(l,2) matched(l,2) given(l,9) matched(l,9:11) ratio aligned ...
                reversal ampl shape sum(coll(:,2)>0) min(coll(:,k+2)) max(coll(:,k+2))];
            v=reshape(rawY(id,l,fields(k),:),m,1);u=reshape(y(id,l,k,:),m,1);r=reshape(rawY(id,l,4,:),m,1);
            assert(max(abs(sum(d.w.*[v u r],1)./[U(id,l) V(id,l) Q(id,l)]-1))<1e-8)
            q=[q;repmat([k l id],m,1) (1:m)' d.w coll(:,[1 2 k+2]) v u r];
        end
    end
    fj_csv(out,'decisions',T,'branch law reference raw matched loss_raw loss_matched end_matched angle_matched at_raw at_matched log_gap log_amplitude log_residual positive_cov min_gain max_gain')
    fj_csv(out,'point',q,'branch law reference slot blocks sig_D cov_KB gain raw matched D')
end
end
