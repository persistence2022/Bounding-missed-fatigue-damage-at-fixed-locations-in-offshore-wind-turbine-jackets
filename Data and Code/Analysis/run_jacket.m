function run_jacket(task,selector)
if nargin<1,task="smoke";end
if nargin<2,selector="";end
task=string(task);selector=string(selector);assert(isscalar(task))
base=["test","pilot","space","pulses","X","main","prior","extension","winner_budget","product","transition","mechanism","amplitude","traces","phase","diagnostics","pair","strict_transfer","conditional","gap","crossing","angle","ablation","thickness","projection","stability","holdout","augmentation","local","branch","readout","exchange","ambiguity","stations","clearance","remedy","pitch","reference_tests","observed","influence","timing","space_time"];
design=["sources","counter","equal","spectrum","envelope","focus","reduced","readings","frontier","precision","apply","reweight","resample","direction","tolprofile","integer","walk","transfer","nested","extra","allshares","priority"];
if task=="all"
    names=["test","pilot","test_design","pilot_design",base(3:end-2),design];
elseif task=="science"
    names=[base(3:end-2),design];
elseif task=="smoke"
    names=["test","pilot","test_design","pilot_design"];
elseif task=="design",names=design;
else,names=task;
end
if numel(names)>1
    assert(isscalar(selector)&&selector=="")
    for name=names,run_jacket(name);end
    return
end
if any(task==[base "exposure"])
    run_mechanics(task,selector);return
end
assert(isscalar(selector)&&~isempty(regexp(char("_"+selector),'^_[0-9a-zA-Z_/]*$','once')))
c=fj_context();r=rng;guard=onCleanup(@()rng(r));rng(c.bootstrap_seed,'twister');
logdir=fullfile(c.cache,'logs');if ~isfolder(logdir),mkdir(logdir);end
t0=datetime('now','TimeZone','local');stamp=string(t0,'yyyyMMdd_HHmmss_SSS');
id=task+"_"+replace(selector,"/","of")+"_"+stamp;
diary(fullfile(logdir,id+".txt"));close=onCleanup(@()diary('off'));
fprintf('Start %s, task %s, selector %s, MATLAB %s, %s\n',string(t0),task,selector,version,computer)
switch task
    case "test_design"
        fj_speed(c,"test");fj_counter(c,"test");fj_equal(c,"test");fj_spectrum(c,"test");
        fj_envelope(c,"test");fj_readings(c,"test");fj_frontier(c,"test");fj_rounding(c,"test");fj_resample(c,"test");fj_sign(c,"test");fj_integer(c,"test");fj_priority(c,"test");
    case "pilot_design"
        fj_source_check(c,"demo");fj_speed(c,"pilot");
        fj_counter(c,"demo");fj_equal(c,"demo");fj_spectrum(c,"demo");fj_sign(c,"demo");
        fj_envelope(c,"demo");fj_focus(c,"demo");fj_tolprofile(c,"demo");
    case "sources",fj_source_check(c,selector);
    case "speed",fj_speed(c,"formal");
    case "counter",fj_counter(c,selector);
    case "equal",fj_equal(c,selector);
    case "spectrum",fj_spectrum(c,selector);
    case "envelope",fj_envelope(c,selector);
    case "focus",fj_focus(c,selector);
    case "tolprofile",fj_tolprofile(c,selector);
    case "integer"
        if selector=="",fj_integer(c,"demo");end
        fj_integer(c,selector);
    case "reduced"
        fj_readings(c,"demo");fj_frontier(c,"demo");fj_apply(c,"demo");
        fj_reweight(c,"demo");fj_resample(c,"demo");
    case "readings"
        if selector==""
            for k=["256" "512" "1024"],fj_readings(c,k);end
        else,fj_readings(c,selector);
        end
    case "frontier",fj_frontier(c,selector);
    case "precision"
        if selector=="",fj_rounding(c,"demo");end
        fj_rounding(c,selector);
    case "apply",fj_apply(c,selector);
    case "reweight",fj_reweight(c,selector);
    case "resample",fj_resample(c,selector);
    case "walk"
        if selector=="",fj_switch_walk(c,"test");fj_switch_walk(c,"demo");end
        fj_switch_walk(c,selector);
    case "transfer"
        if selector=="",fj_transfer_gap(c,"test");fj_transfer_gap(c,"demo");end
        fj_transfer_gap(c,selector);
    case "nested"
        if selector=="",fj_nested(c,"test");fj_nested(c,"demo");end
        fj_nested(c,selector);
    case "extra"
        if selector=="",fj_extra_nodes(c,"demo");end
        fj_extra_nodes(c,selector);
    case "allshares"
        if selector=="",fj_allshares(c,"test");fj_allshares(c,"demo");end
        fj_allshares(c,selector);
    case "support_audit"
        fj_complete_pack(c,"test");
        if selector==""
            for study=["X","R_D","R_I","T_D","T_I","W_D","W_I"]
                fj_complete_pack(c,study);
            end
        elseif selector~="test"
            fj_complete_pack(c,selector);
        end
    case "priority"
        if selector=="",fj_priority(c,"test");fj_priority(c,"demo");end
        fj_priority(c,selector);
    case "direction",fj_sign(c,selector);
    otherwise,error('Unknown task %s',task)
end
info=dir(fullfile(c.root,'*.m'));
[key,meta]=fj_codekey(c,["parameters.json" "inputs/jobs.csv" "inputs/environment.csv" sort(string({info.name}))]);
t1=datetime('now','TimeZone','local');
log=struct('start',string(t0,'yyyy-MM-dd HH:mm:ss Z'),'finish',string(t1,'yyyy-MM-dd HH:mm:ss Z'),...
    'task',task,'selector',selector,'seconds',seconds(t1-t0),'matlab',version,'platform',computer,...
    'fingerprint',key,'environment',meta,'seed',c.bootstrap_seed,'completed',true);
fj_json(fullfile(logdir,id+".json"),log);
fprintf('Completed %s in %.3f s.\n',id,log.seconds)
end
