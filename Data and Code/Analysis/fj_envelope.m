function fj_envelope(c,which)
if nargin<2,which="";end
which=string(which);assert(isscalar(which))
if which=="test"
    x=(0:270)'/270;A={[0 0 0;80 42 20;0 0 0],zeros(12,3),[90*sin(8*pi*x) 56*cos(1.7*pi*x) -33*sin(24*pi*x)]};
    unit=cell(numel(A),1);
    for k=1:numel(A)
        [~,u]=fj_envelope_row(A{k},16,128);unit{k}=[repmat(k,size(u,1),1) u];
    end
    fj_csv(fullfile(c.record,'analytic','commonarc'),'trials',vertcat(unit{:}),...
        'fixture grid vertices interior anchor_error simple_low simple_up common_low common_up max_width');
    return
end
demo=which=="demo";tag="T";n=1024;
if demo,tag="pilot";c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');n=64;end
pairs=[1 18;1 52;2 46;2 52];
workers=1:4;
if ~demo&&which~="",workers=str2double(which);assert(ismember(workers,1:4));end
f=fj_section(c.data);dep=["fj_commonarc.m" "fj_envelope_row.m" "fj_gap_bounds.m" "fj_envelope.m"];
[code,spec]=fj_codekey(c,dep);root=fullfile(c.cache,'commonarc');
if ~isfolder(root),mkdir(root);end
for id=workers
    path=pairs(id,1);map=["I","D"];map=map(path);section=pairs(id,2);
    d=fj_cases(c,tag+"_"+map);K=fj_key(c,d);g=d.g;
    prior=load(fullfile(d.dest,'reference.mat'),'Q','t');assert(isequal(prior.t.counts,K.counts))
    levels=g*2.^(0:round(log2(n/g)));
    out=fullfile(c.out,'readings','profiles',map+string(section));
    E=cell(d.nr,numel(levels));T=cell(d.nr,1);records=d.jobs;
    keys=strings(d.nr,1);hash=keys;reuse=zeros(d.nr,1);
    for slot=1:d.nr
        t=tic;key=fj_hash(code+"|"+K.counts(slot)+"|"+string(section)+"|"+string(n),"text");
        keys(slot)=key;p=fullfile(root,key);ok=false;
        if isfile(p+".mat")&&isfile(p+".json")
            rec=jsondecode(fileread(p+".json"));
            if rec.key==key&&string(rec.sha256)==fj_hash(p+".mat")
                a=load(p+".mat");assert(a.hashID==key);Z=a.Z;test=a.test;ok=true;
            end
        end
        if ~ok
            raw=fj_binary(d.files(slot),f,d.short);
            if path==1,X=raw.I*f.He(:,:,section)';else,X=raw.X(:,:,section);end
            clear raw
            [Z,test]=fj_envelope_row(X,g,n);
            hashID=key;save(p+".mat",'hashID','test','Z','-v7');
            rec=struct('key',key,'source',K.counts(slot),'code',code,'sha256',fj_hash(p+".mat"));
            fj_json(p+".json",rec)
        end
        w=prior.Q((section-1)*g+(1:g),3:5,slot);
        delta=max(abs(Z{1}(:,1:3)-w)./max(w,1e-30),[],'all');assert(delta<1e-7)
        for k=1:numel(levels)
            m=levels(k);
            E{slot,k}=[repmat(slot,m,1) (0:m-1)'*360/m Z{k}];
        end
        T{slot}=[repmat([slot delta],size(test,1),1),test];
        hash(slot)=rec.sha256;reuse(slot)=ok;
        fprintf('%s%d slot %d of %d, reused %d, %.2f s.\n',map,section,slot,d.nr,ok,toc(t))
    end
    records.key=keys;records.hash=hash;records.used_cache=reuse;records.upstream=K.counts;
    fj_csv(out,'records',records)
    fj_csv(out,'audit',vertcat(T{:}),'slot control grid vertices interior anchor_error simple_low simple_up common_low common_up max_width')
    labs=["value" "lo" "hi" "lo_a" "lo_b" "lo_c" "lo_d" "hi_a" "hi_b" "hi_c" "hi_d"];
    fn=strjoin(["slot" "angle_deg" reshape(["air";"cp";"free"]+"_"+labs,1,[])]," ");
    for k=1:numel(levels)
        fj_csv(out,"grid_"+string(levels(k)),vertcat(E{:,k}),fn)
    end
    fj_json(fullfile(out,'dependencies.json'),struct('dependencies',spec,'key',code,'grid',levels,...
        'section',section,'indicator',path,'source',K.counts))
end
end
