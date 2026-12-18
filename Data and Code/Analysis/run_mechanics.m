function run_mechanics(task,selector)
if nargin<1,task="all";end
if nargin<2,selector="";end
task=string(task);selector=string(selector);
c=fj_context();r0=rng;reset=onCleanup(@()rng(r0));rng(c.bootstrap_seed,'twister')
logdir=fullfile(c.cache,'logs');if ~isfolder(logdir),mkdir(logdir);end
t0=datetime('now','TimeZone','local');stamp=string(t0,'yyyyMMdd_HHmmss_SSS');
tag=task+"_"+join(selector,"_")+"_"+stamp;
diary(fullfile(logdir,tag+".txt"));close=onCleanup(@()diary('off'));
fprintf('Start %s, task %s, selector %s, MATLAB %s, %s\n',string(t0),task,join(selector,","),version,computer)
switch task
    case "all"
        for s=["test","pilot","space","pulses","X","main","prior","extension","winner_budget","product","transition","mechanism","amplitude","traces","phase","diagnostics","pair","strict_transfer","conditional","gap","crossing","angle","ablation","thickness","projection","stability","holdout","augmentation","local","branch","readout","exchange","ambiguity","stations","clearance","remedy","pitch","reference_tests","observed","influence","timing","space_time"]
            run_mechanics(s)
        end
    case "test"
        d=fullfile(c.record,'analytic');
        fj_module(d);fj_games_test(d);fj_sector_test(d);fj_curve_test(d);
        fj_hidden(fullfile(c.out,'theory'));fj_xcheck(fullfile(c.out,'Xmodel'));
        fj_boot_test(c);fj_minset_test(c);fj_remedy(c,"test");fj_branch(c,"test");fj_conditional(c,"test");fj_gap(c,"test");fj_crossing(c,"test");fj_thickness(c,"test");fj_strict_transfer(c,"test");fj_winner_budget(c,"test");fj_gain_test(c);fj_radius_test(c);fj_gain_margin_test(c);
        fj_eight(fullfile(c.out,'theory','probes'));fj_alias(fullfile(c.out,'theory','order'));
        fj_sensor_demo(c);fj_ring(c);fj_station_test();fj_ablation(c,"test");fj_space_test(c);fj_projection(c,"test");fj_stability(c,"test");fj_pulses(c,"test");fj_prior(c,"test");fj_product(c,"test");fj_transition(c,"test");fj_clearance(c,"test");fj_pitch(c,"test");fj_reference_tests(c,"test");fj_augment_test(c);fj_exchange_test();fj_ambiguity_test();fj_phase(c,"test");
    case "pilot"
        full=fullfile(c.record,'pilot');
        fj_smoke(fullfile(c.data,'preflight','aligned','F04_R01','base.outb'),full);
        fj_pilot(full);q=c;q.out=full;q.cache=fullfile(c.cache,'pilot');
        fj_study(q,'pilot_D');fj_study(q,'pilot_I');
        fj_pairs(c,"demo");fj_strict_transfer(c,"demo");fj_extension(c,"demo");fj_winner_budget(c,"demo");fj_shared(c,"demo");fj_product(c,"demo");
        fj_spatial(c,"demo");fj_exposure(c,"demo");fj_conditional(c,"demo");fj_gap(c,"demo");fj_crossing(c,"demo");
        fj_angles(c,"demo");fj_ablation(c,"demo");fj_thickness(c,"demo");fj_holdout(c,"demo");fj_augment(c,"demo");fj_space(c,"demo");fj_projection(c,"demo");fj_stability(c,"demo");fj_pulses(c,"demo");fj_diagnostics(c,true);fj_pack_test(c);
        fj_amplitude(c,"demo");fj_traces(c,"demo");fj_phase(c,"demo");
        fj_local(c,"demo");fj_branch(c,"demo");fj_readout(c,"demo");fj_exchange(c,"demo");fj_ambiguity(c,"demo");fj_stations(c,"demo");fj_clearance(c,"demo");fj_remedy(c,"demo");fj_pitch(c,"demo");fj_validation_run(c);fj_observed(c,"route");
    case "X",fj_study(c,'X');
    case "main"
        if isscalar(selector)&&selector=="",seq=["T_D","T_I","R_D","R_I","W_D","W_I"];else,seq=selector;end
        for item=seq,fj_study(c,item);end
    case "extension"
        fj_extension(c,selector);fj_shared(c,selector);
    case "product",fj_product(c,selector);
    case "transition",fj_transition(c,selector);
    case "mechanism"
        if isscalar(selector)&&selector=="",selector=["X","T","R","W"];end
        for s=selector
            fj_spatial(c,s);
            if s=="X",fj_exposure(c,s);else,fj_exposure(c,[s+"_D" s+"_I"]);end
        end
    case "winner_budget",fj_winner_budget(c,selector);
    case "exposure",fj_exposure(c,selector);
    case "amplitude",fj_amplitude(c,selector);
    case "traces",fj_traces(c,selector);
    case "phase",fj_phase(c,selector);
    case "diagnostics"
        assert(isscalar(selector)&&any(selector==["","spectra","comparison"]))
        if selector~="comparison",fj_study(c,'N_D');fj_study(c,'N_I');end
        if selector~="spectra",fj_diagnostics(c);end
    case "conditional",fj_conditional(c,selector);
    case "gap",fj_gap(c,selector);
    case "crossing",fj_crossing(c,selector);
    case "strict_transfer",fj_strict_transfer(c,selector);
    case "pair",fj_pairs(c,selector);
    case "angle",fj_angles(c,selector);
    case "thickness",fj_thickness(c,selector);
    case "ablation",fj_ablation(c,selector);
    case "augmentation",fj_augment(c,selector);
    case "holdout",fj_holdout(c,selector);
    case "pulses",fj_pulses(c,selector);
    case "prior",fj_prior(c,selector);
    case "space",fj_space(c,selector);
    case "projection",fj_projection(c,selector);
    case "stability",fj_stability(c,selector);
    case "branch",fj_branch(c,selector);
    case "local",fj_local(c,selector);
    case "readout",fj_readout(c,selector);
    case "exchange",fj_exchange(c,selector);
    case "ambiguity",fj_ambiguity(c,selector);
    case "stations"
        if selector=="test",fj_station_test();else,fj_stations(c,selector);end
    case "remedy",fj_remedy(c,selector);
    case "clearance",fj_clearance(c,selector);
    case "pitch",fj_pitch(c,selector);
    case "reference_tests",fj_reference_tests(c,selector);
    case "observed",fj_observed(c,selector);
    case "influence",fj_influence(c,selector);
    case "timing"
        if isscalar(selector) && selector=="",selector=["T_D","T_I","R_D","R_I","W_D","W_I","X"];end
        fj_timing(c,selector);
    case "space_time",fj_space_time(c,selector);

    otherwise,error('Unknown task %s',task)
end
t1=datetime('now','TimeZone','local');
log=struct('start',string(t0,'yyyy-MM-dd HH:mm:ss Z'),'finish',string(t1,'yyyy-MM-dd HH:mm:ss Z'),...
    'task',task,'selector',selector,'seconds',seconds(t1-t0),'matlab',version,'platform',computer,...
    'threads',maxNumCompThreads,'configuration',fj_hash(fullfile(c.root,'parameters.json')),'completed',true);
fj_json(fullfile(logdir,tag+".json"),log);
fprintf('Completed %s in %.3f s.\n',tag,log.seconds)
end
