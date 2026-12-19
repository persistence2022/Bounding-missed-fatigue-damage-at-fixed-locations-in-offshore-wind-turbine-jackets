function report = run_research(task,option,workers)
if nargin<1,task="smoke";end
if nargin<2,option="";end
if nargin<3,workers=0;end
task=string(task);option=string(option);
assert(isscalar(task)&&isscalar(option)&&isnumeric(workers)&&isscalar(workers)&&workers>=0&&fix(workers)==workers)
here=string(fileparts(mfilename("fullpath")));
main=fullfile(here,"Main Figures");supp=fullfile(here,"Supplement");analysis=fullfile(here,"Analysis");
before=path;state=rng;restore=onCleanup(@()reset_environment(before,state));
seedinfo=jsondecode(fileread(fullfile(analysis,"parameters.json")));
rng(seedinfo.bootstrap_seed,'twister')
report=struct('task',task);
switch task
    case {"smoke","science","all","design","main","observed","reference_tests"}
        addpath(analysis,'-begin')
        assert(string(which('run_jacket'))==fullfile(analysis,'run_jacket.m'))
        run_jacket(task,option)
        report.folder=fullfile(analysis,"results");
    case "analysis"
        assert(strlength(option)>0)
        addpath(analysis,'-begin')
        assert(string(which('run_jacket'))==fullfile(analysis,'run_jacket.m'))
        run_jacket(option)
        report.folder=fullfile(analysis,"results");
    case {"factors","factor_smoke"}
        addpath(analysis,'-begin')
        assert(string(which('fj_local_factors'))==fullfile(analysis,'fj_local_factors.m'))
        if option=="",option=string(tempname);end
        mode="full";if task=="factor_smoke",mode="smoke";end
        report.values=fj_local_factors(here,option,mode);
        if task=="factors",report.values.state_precision=fj_state_precision(here,option);end
        report.folder=option;
    case "examples"
        folder=fullfile(main,"Workflow");addpath(folder,'-begin')
        assert(string(which('check_introduction'))==fullfile(folder,'check_introduction.m'))
        report.values=check_introduction();
    case {"junction","tower"}
        addpath(supp,'-begin')
        if option=="",option="record";end
        out=string(tempname);
        if task=="junction"
            assert(string(which('recount_junction'))==fullfile(supp,'recount_junction.m'))
            report.values=recount_junction(option,workers,out);
        else
            assert(string(which('recount_tower'))==fullfile(supp,'recount_tower.m'))
            report.values=recount_tower(option,out);
        end
        report.folder=out;
    case "figures"
        if option=="",option=string(tempname);end
        assert(~isfolder(option)&&~isfile(option),'Use a new output folder')
        [ok,msg]=mkdir(option);assert(ok,'%s',msg)
        [ok,loc]=fileattrib(option);assert(ok)
        out=string(loc.Name);
        folder=fullfile(main,"Results");addpath(folder,'-begin')
        assert(string(which('run_results'))==fullfile(folder,'run_results.m'))
        run_results(fullfile(out,"Main"))
        path(before);addpath(supp,'-begin')
        assert(string(which('run_supplement'))==fullfile(supp,'run_supplement.m'))
        run_supplement(fullfile(out,"Supplement"))
        report.folder=out;
    otherwise
        error('Choose smoke, main, science, design, observed, reference_tests, all, analysis, factors, factor_smoke, examples, junction, tower or figures')
end
end
function reset_environment(before,state)
path(before)
rng(state)
end
