function fj_extra_nodes(c,selector)
if nargin<2,selector="";end
demo=selector=="demo";assert(demo||selector=="")
dest=fullfile(c.out,'mapping','extra');slots=1:33;
if demo,dest=fullfile(c.record,'extra','reduced');slots=[2 14 31];end
f=fj_section(c.data);d=fj_cases(c,"T_I");b=fj_cases(c,"T_D");
assert(isequal(d.files,b.files)&&isequal(d.jobs,b.jobs)&&d.nr==33)
idx=[0;7;8;9;10;11];m=10;n=256;g=64;
rel=replace(erase(d.files,fullfile(c.root,"inputs")+filesep),filesep,"/");
rel="inputs/"+rel;
labels=["results/studies/T_I/" "results/studies/T_D/"];
paths=["fj_extra_nodes.m" "fj_binary.m" "fj_section.m" "j6_maps.m" "j6_frame.m" "fj_range.m" ...
    "fj_direct.m" "fj_cases.m" "fj_csv.m" "fj_json.m" "fj_codekey.m" "parameters.json" ...
    "inputs/table_A1.csv" labels+"record_values.csv" labels+"reference_keys.csv" "inputs/jobs.csv"];
p=dir(fullfile(c.data,'structure','*.csv'));
[key,context]=fj_codekey(c,[paths "inputs/structure/"+string({p.name}) rel(slots)']);
Y=cell(2,1);Z=Y;
for k=1:2
    file=fullfile(c.root,labels(k));
    Y{k}=readmatrix(fullfile(file,'record_values.csv'),'NumHeaderLines',1);
    Z{k}=readtable(fullfile(file,'reference_keys.csv'),'TextType','string');
    assert(all(Z{k}.slot==d.jobs.slot)&&all(Z{k}.record==d.jobs.record))
end
R=[];maxerr=0;
for j=slots
    loc=find(context.paths==rel(j));assert(isscalar(loc))
    raw=fj_binary(d.files(j),f,d.short);
    for k=1:2
        rr=Z{k};assert(rr.input_hash(j)==context.sha256(loc))
        if k==1,U=raw.I*f.He(:,:,m)';else,U=raw.X(:,:,m);end
        q=fj_direct(U,n,1+idx);v=Y{k};
        ix=mod(idx,4)==0;a=(j-1)*3840+(m-1)*g+idx(ix)/4+1;
        assert(all(v(a,2)==j)&&all(v(a,1)==(m-1)*g+idx(ix)/4+1))
        maxerr=max(maxerr,max(abs(q(ix,3:5)./v(a,5:7)-1),[],'all'));
        R=[R;repmat([j k m],numel(idx),1) idx idx*360/n q(:,3:5) ix];
    end
end
assert(maxerr<1e-8&&all(isfinite(R)&R>=0,'all'))
fj_csv(dest,'scores',R,'slot map section angle_index theta air cp free anchor')
fj_json(fullfile(dest,'record.json'),struct('key',key,'inputs',context,'max_anchor',maxerr,'slots',slots,'angles',idx))
fprintf('Checked %d histories, %d paired positions. Maximum anchor mismatch %.4g.\n',numel(slots),numel(slots)*numel(idx),maxerr)
end
