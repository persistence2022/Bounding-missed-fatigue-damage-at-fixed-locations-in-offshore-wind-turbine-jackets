function fj_tolprofile(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if selector=="demo"
    n=256;tag="pilot";prev=64;c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
else,n=8192;prev=1024;tag="T";end
d=fj_cases(c,tag+"_I");keys=fj_key(c,d);
out=fullfile(c.out,'readings','tolprofile');parent=fullfile(c.out,'readings','profiles','I18');
meta=jsondecode(fileread(fullfile(parent,'dependencies.json')));assert(isequal(string(meta.source),keys.counts))
tab=readmatrix(fullfile(parent,"grid_"+prev+".csv"),'NumHeaderLines',1);
F=fj_section(c.data);code=fj_codekey(c,["fj_tolprofile.m","fj_envelope_row.m","fj_commonarc.m","fj_gap_bounds.m"]);
root=fullfile(c.cache,'tolprofile');if ~isfolder(root),mkdir(root);end
use=1:d.nr;worker=false;
if contains(selector,"/")
    z=str2double(split(selector,"/"));assert(numel(z)==2&&all(z>=1&z==floor(z))&&z(1)<=z(2))
    worker=true;use=use(mod(use-1,z(2))==z(1)-1);
end
G=cell(d.nr,1);Q=G;idx=d.jobs;labels=strings(d.nr,1);dig=labels;
for r=use
    clk=tic;key=fj_hash(code+"|"+keys.counts(r)+"|"+string(n),"text");p=fullfile(root,key);ok=false;
    if isfile(p+".mat")&&isfile(p+".json")
        rec=jsondecode(fileread(p+".json"));
        if rec.key==key&&rec.sha256==fj_hash(p+".mat")
            a=load(p+".mat");assert(a.id==key);bold=a.bold;T=a.T;ok=true;
        end
    end
    if ~ok
        raw=fj_binary(d.files(r),F,d.short);x=raw.I*F.He(:,:,18)';clear raw
        [Y,T]=fj_envelope_row(x,prev,n);bold=Y{end};id=key;
        save(p+".mat",'bold','T','id','-v7')
        rec=struct('key',key,'source',keys.counts(r),'sha256',fj_hash(p+".mat"),'code',code);
        fj_json(p+".json",rec)
    end
    prior=tab((r-1)*prev+(1:prev),3:5);
    err=max(abs(bold(1:n/prev:n,1:3)./prior-1),[],'all');assert(err<1e-8)
    if ~worker
        G{r}=[repmat(r,n,1) (0:n-1)'*360/n bold];labels(r)=key;dig(r)=rec.sha256;
        Q{r}=[repmat([r err],size(T,1),1) T];
    end
    fprintf('I18 %d slot %d, reused %d, %.2f s.\n',n,r,ok,toc(clk))
end
if worker,return,end
idx.key=labels;idx.hash=dig;idx.upstream=keys.counts;
fj_csv(out,'index',idx)
fj_csv(out,'check',vertcat(Q{:}),'slot control grid vertices interior anchor_error simple_low simple_up common_low common_up max_width')
labs=["value" "lo" "hi" "lo_a" "lo_b" "lo_c" "lo_d" "hi_a" "hi_b" "hi_c" "hi_d"];
fn=strjoin(["slot" "angle_deg" reshape(["air";"cp";"free"]+"_"+labs,1,[])]," ");
fj_csv(out,'I18',vertcat(G{:}),fn)
end
