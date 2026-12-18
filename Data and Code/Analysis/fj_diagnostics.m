function fj_diagnostics(c,demo)
if nargin<2,demo=false;end
out=fullfile(c.out,'resolution');
t=fj_cases(c,'T_D');n=fj_cases(c,'N_D');
[P,V]=fj_replacements(t.jobs,n.jobs);
if demo,out=fullfile(c.cache,'validation','resolution');end
fj_csv(out,'definitions',V)
fj_csv(out,'matching',P,'group contrast slot base_N variant_N weight')
for path=["D","I"]
    if demo
        d=load(fullfile(c.record,'pilot','studies',"pilot_"+path,'reference.mat'),'Q');
        Q=d.Q(:,:,ones(t.nr,1));g=32;
        mt=["aligned","mesh03","modes06","modes30","oblique","timehalf"];
        [a,idx]=ismember(n.jobs.series,mt);assert(all(a))
        M=d.Q(:,:,idx);
    else
        g=t.g;ta=fj_cases(c,"T_"+path);nb=fj_cases(c,"N_"+path);
        aa=load(fullfile(ta.dest,'reference.mat'),'Q','t');bb=load(fullfile(nb.dest,'diagnostics.mat'),'Q','t');
        check0=fj_key(c,ta);check1=fj_key(c,nb);
        assert(isequal(aa.t.counts,check0.counts)&&isequal(bb.t.counts,check1.counts))
        Q=aa.Q;M=bb.Q;
    end
    [v,w,u]=fj_variation(Q,M,P,t.w,g);
    hd="group contrast slot base_N variant_N weight law scope ";
    code="base_position alternative_position base_peak alternative_peak ratio base_at_alternative alternative_at_base base_best_on_alternative_end loss end_loss angle_loss same_end same_position equivalent runner runner_gap runner_end end_gap flagged";
    fj_csv(out,path+"_global",v,hd+code)
    fj_csv(out,path+"_flags",v(v(:,end)==1,:),hd+code)
    fj_csv(out,path+"_sections",w,hd+"section base_position alternative_position base_peak alternative_peak ratio alternative_at_base_ratio base_at_alternative_ratio loss")
    fj_csv(out,path+"_local",u,hd+"position section theta_deg base alternative ratio normalized_difference base_share alternative_share record_base record_alternative base_fraction_year alternative_fraction_year")
    assert(all(isfinite(v),'all')&&size(v,1)==90&&size(w,1)==5400)
    fprintf('Resolution %s. Flagged %d of %d point comparisons.\n',path,sum(v(:,end)),height(v))
end
end
