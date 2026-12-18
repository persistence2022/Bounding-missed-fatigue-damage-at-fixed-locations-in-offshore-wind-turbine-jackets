function fj_source_check(c,mode)
if nargin<2,mode="";end
demo=mode=="demo";
[jobs,env]=fj_exposure_inputs(c);
if demo,seq=["pilot_D" "pilot_I"];c.out=fullfile(c.record,'pilot');
else,seq=["T_D" "T_I" "R_D" "R_I" "W_D" "W_I" "N_D" "N_I" "X"];end
h=readtable(fullfile(c.root,'input_hashes.csv'),'TextType','string','VariableNamingRule','preserve');
tab=table();Q=table();test=0;
for tag=seq
    d=fj_cases(c,tag);t=fj_key(c,d);nr=d.nr;
    old=readtable(fullfile(d.dest,'reference_keys.csv'),'TextType','string','VariableNamingRule','preserve');
    assert(isequal(old.input_hash,t.responses)&&isequal(old.key,t.counts))
    assert(isequal(old(:,1:3),d.jobs(:,{'slot','series','record'})))
    if d.phys
        u=replace(erase(string(d.files),string(c.root)+filesep),string(filesep),"/");
        [ok,i]=ismember(u,h.relative_path);assert(all(ok)&&isequal(h.sha256(i),t.responses))
    end
    if d.tag=="N"
        z=load(fullfile(d.dest,'diagnostics.mat'),'Q','t');
        b=readtable(fullfile(d.dest,'records.csv'),'TextType','string');
        assert(isequal(b,d.jobs)&&all(b.weight==0)&&all(isfinite(z.Q)&z.Q>=0,'all'))
        err=0;
    else
        z=load(fullfile(d.dest,'reference.mat'),'Q','t','Y','G','A');
        err=fj_reference_guard(d,z);
        if tag==seq(1)
            wrong=z;wrong.A.w(1)=wrong.A.w(1)+1;
            try
                fj_reference_guard(d,wrong)
            catch ex
                assert(strcmp(ex.identifier,'fj:weight'));test=test+1;
            end
            wrong=z;wrong.Y(1,1)=wrong.Y(1,1)+1;
            try
                fj_reference_guard(d,wrong)
            catch ex
                assert(strcmp(ex.identifier,'fj:derived'));test=test+1;
            end
            clear wrong
        end
    end
    assert(isequal(z.t.counts,t.counts))
    a=d.jobs;a.study=repmat(tag,nr,1);a.input_hash=t.responses;a.key=t.counts;
    tab=[tab;a];
    row=table(tag,nr,sum(d.w),err,'VariableNames',{'study','records','weight_sum','annual_error'});
    Q=[Q;row];
    fprintf('Verified %s with %d responses.\n',tag,nr)
end
assert(test==2)
name="formal";
if demo
    assert(numel(unique(tab.key))==12);name="pilot";
else
    assert(height(tab)==140&&numel(unique(tab.key))==118)
    for j=["D" "I"]
        a=tab(tab.study=="T_"+j&tab.realization==7,:);b=tab(tab.study=="R_"+j,:);
        assert(isequal(a.key,b.key)&&max(abs(b.weight-3*a.weight))<1e-9)
        u=tab(tab.study=="W_"+j,:);assert(isequal(u.record,b.record)&&isequal(u.weight,b.weight)&&all(u.key~=b.key))
    end
end
q=fullfile(c.record,'source',name);fj_csv(q,'identity',tab);fj_csv(q,'exposure',Q)
fj_csv(q,'controls',[height(jobs) height(env) height(tab) numel(unique(tab.key)) test],'integrations states slots unique_keys rejected_mutations')
end
