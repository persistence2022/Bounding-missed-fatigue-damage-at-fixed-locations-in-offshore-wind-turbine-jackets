function [jobs,env]=fj_exposure_inputs(c)
root=c.root;
p=["inputs/jobs.csv" "inputs/environment.csv" "parameters.json"];
expected=["eb73ae700d17fa234a99355c4f1230e393047c4090d3bb4bef9e6aff245fef01" ...
    "e7444095e7a91c666ddd51c53fb1e749f471c4549828241d22a73d30a1deb614" ...
    "318a85b3dcd9660d965c0efba084251e88ccca8a5507276749e223c9cc5e684d"];
for k=1:numel(p)
    assert(fj_hash(fullfile(root,p(k)))==expected(k),'fj:cohort','Changed study definition at %s',p(k))
end
jobs=readtable(fullfile(root,p(1)),'TextType','string','VariableNamingRule','preserve');
env=readtable(fullfile(root,p(2)),'VariableNamingRule','preserve');
assert(isequal(env.Uhub_ms,(4:2:24)')&&all(env.probability>0)&&abs(sum(env.probability)-1)<1e-12)
assert(height(jobs)==56 && numel(unique(jobs.series+"_"+jobs.record))==56)
assert(all(jobs.record==compose("F%02d_R%02d",jobs.group,jobs.realization)))
assert(all(jobs.seconds==700&jobs.output_s==c.sample_s))
T=sortrows(jobs(jobs.series=="aligned",:),{'group','realization'});
assert(isequal(T.group,repelem((1:11)',3))&&isequal(T.realization,repmat((7:9)',11,1)))
assert(numel(unique(T.wind_seed))==33&&numel(unique(T.wave_seed))==33)
assert(max(abs(T.annual_blocks-c.year_blocks*env.probability(T.group)/3))<1e-10)
assert(all(jobs.annual_blocks(jobs.series~="aligned")==0))
names=["aligned" "oblique" "mesh03" "modes06" "modes30" "timehalf"];
spec=[0 21 2 .005;45 21 2 .005;0 21 3 .005;0 6 2 .005;0 30 2 .0025;0 21 2 .0025];
for j=1:numel(names)
    h=sortrows(jobs(jobs.series==names(j),:),{'group','realization'});
    if j==1,g=T;
    elseif j==2,g=T(T.realization==7,:);
    else,g=T(T.realization==7&ismember(T.group,[4 5 11]),:);end
    assert(isequal(h.record,g.record)&&isequal(h.wind_seed,g.wind_seed)&&isequal(h.wave_seed,g.wave_seed))
    assert(all(h{:,{'heading','modes','divisions','dt'}}==spec(j,:),'all'))
end
end
