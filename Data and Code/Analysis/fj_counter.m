function fj_counter(c,selector)
if nargin<2,selector="";end
selector=string(selector);assert(isscalar(selector))
if selector=="test",fj_counter_unit(c);return,end
demo=selector=="demo";seq=["T","W","R"];worker=0;width=1;
if demo,seq="pilot";c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
elseif contains(selector,"/")
    z=str2double(split(selector,"/"));assert(numel(z)==2&&all(z>=1&z==floor(z))&&z(1)<=z(2))
    worker=z(1);width=z(2);seq=["T","W"];
elseif selector~="",assert(any(selector==seq)),seq=selector;
end
root=fullfile(c.cache,'factorial');if ~isfolder(root),mkdir(root);end
M=fj_section(c.data);
deps=["fj_counter_record.m" "fj_shortcount.m" "fj_turns.m"];
[code,meta]=fj_codekey(c,deps);method=2;offset=0;
for tag=seq
    d=fj_cases(c,tag+"_D");n=60*d.g;nr=d.nr;
    keys=fj_key(c,d);
    z=load(fullfile(d.dest,'reference.mat'),'t');
    assert(isequal(z.t.counts,keys.counts))
    ids=(1:nr)';iw=ids;
    if worker,iw=ids(mod(offset+ids-1,width)==worker-1);end
    offset=offset+nr;
    if ~worker
        R=zeros(n,3,8,2,nr);E=zeros(2,12,nr);U=zeros(2,8,3,nr);
        used=zeros(nr,1);names=strings(nr,1);dig=names;
    end
    for slot=iw'
        t=tic;key=fj_hash(code+"|"+keys.counts(slot)+"|"+string(method)+"|"+string(d.short),"text");
        path=fullfile(root,key);m=path+".mat";j=path+".json";ok=false;
        if isfile(m)&&isfile(j)
            rec=jsondecode(fileread(j));
            if string(rec.key)==key&&string(rec.sha256)==fj_hash(m)
                a=load(m,'val','eng','cost','id');
                assert(string(a.id)==key&&isequal(size(a.val),[n 3 8 2]))
                val=a.val;eng=a.eng;cost=a.cost;ok=true;
            end
        end
        if ~ok
            raw=fj_binary(d.files(slot),M,d.short);
            [val,eng,cost]=fj_counter_record(raw,M,d.g,method,d.short);clear raw
            id=key;save(m,'val','eng','cost','id','-v7')
            rec=struct('key',key,'source',keys.counts(slot),'code',code,'input',keys.responses(slot),...
                'method',method,'sha256',fj_hash(m),'seconds',toc(t),'release',version,'series',d.jobs.series(slot),'record',d.jobs.record(slot));
            fj_json(j,rec)
        end
        if ~worker
            R(:,:,:,:,slot)=val;E(:,:,slot)=eng;U(:,:,:,slot)=cost;
            used(slot)=ok;names(slot)=key;dig(slot)=rec.sha256;
        end
        fprintf('Counterfactual %s %02d of %d saved, reused %d, %.3f s.\n',tag,slot,nr,ok,toc(t))
    end
    if ~worker
        out=fullfile(c.out,'mechanism',tag);jj=d.jobs;
        jj.source=keys.counts;jj.key=names;jj.file_hash=dig;jj.reused=used;
        fj_csv(out,'records',jj)
        fj_json(fullfile(out,'basis.json'),struct('definition',code,'software',meta,...
            'grid',d.g,'weights',d.w,'weight_files',[fj_hash(fullfile(c.data,'environment.csv')),fj_hash(fullfile(c.data,'jobs.csv'))],...
            'selector',method,'assembly',fj_codekey(c,["fj_counter.m","fj_counter_collect.m","fj_metrics.m"])))
        fj_counter_collect(c,d,R,E,U,out);
    end
end
end
