function run_supplement(out)
root=string(fileparts(mfilename('fullpath')));
if nargin==0
    out=string(tempname(root));
end
out=string(out);
assert(isscalar(out)&&strlength(out)>0)
if isfolder(out)
    listing=dir(out);
    assert(isempty(listing(~ismember({listing.name},{'.','..'}))),'Choose an empty output directory.')
else
    [ok,msg]=mkdir(out);assert(ok,'%s',msg)
end
old=path;
guard=onCleanup(@()path(old));
addpath(fullfile(root,"plots"))
c=struct('root',root,'figs',out,'margin',2e-8);
rng(20261214,'twister')
ids=["S2","S3","S4","S5","S6","S7","S8","S9","S10","S11","S12","S13","S14","S15","S16","S17","S18","S19","S21","S22","S23","S24","S25","S26","S27","S28","S29","S31","S32","S33","S34","S35","S36","S37","S38","S39","S40","S41","S42","S43","S44","S45","S46","S47","S48","S49"];
makers={@fj_figcycles,@fj_figarm,@fj_figresolution,@fj_figoperating,@fj_figproof,@fj_figproof,@fj_figspace,@fj_figspace,@fj_figmargin,@fj_figbenchmark,@fj_figacceleration,@fj_figretention,@fj_figtransition,@fj_figaugment,@fj_figopposite,@fj_figthickness,@fj_figannual,@fj_figamplitude,@fj_figeffects,@fj_figranges,@fj_figdirection,@fj_figtransfer,@fj_figstrict,@fj_figconditional,@fj_figgap,@fj_figsample,@fj_figmass,@fj_figprecision,@fj_figpacking,@fj_figsettings,@fj_figheadings,@fj_figmesh,@fj_figbranch,@fj_figpitch,@fj_figremedy,@fj_figexchange,@fj_figambiguity,@fj_figtests,@fj_figmeasured,@fj_figinfluence,@fj_figorigin,@fj_fignested,@fj_figshares,@fj_figpriority,@fj_figlocal,@fj_figrounding};
assert(numel(makers)==numel(ids) && numel(unique(ids))==numel(ids))
for j=1:numel(makers)
    id=ids(j);
    makers{j}(c,id)
    nm="Figure_"+id;
    ref=fullfile(root,"display",nm);
    files=dir(fullfile(ref,"*.csv"));
    assert(~isempty(files))
    assert(numel(files)==numel(dir(fullfile(out,nm,"Data","*.csv"))))
    for k=1:numel(files)
        filename=files(k).name;
        a=fileread(fullfile(ref,filename));
        b=fileread(fullfile(out,nm,"Data",filename));
        a=replace(string(a),sprintf('\r\n'),newline);
        b=replace(string(b),sprintf('\r\n'),newline);
        if a~=b
            u=splitlines(a);v=splitlines(b);
            assert(isequal(size(u),size(v)) && u(1)==v(1))
            x=readmatrix(fullfile(ref,filename),'NumHeaderLines',1);
            y=readmatrix(fullfile(out,nm,"Data",filename),'NumHeaderLines',1);
            assert(isequal(size(x),size(y)) && isequaln(x(~isfinite(x)),y(~isfinite(x))))
            assert(isequal(isfinite(x),isfinite(y)))
            integers=x==round(x) & isfinite(x);
            assert(isequal(x(integers),y(integers)))
            g=isfinite(x);
            delta=abs(x(g)-y(g));
            assert(all(delta<=8*eps(max(1,abs(x(g)))),'all'),'Numeric difference in %s %s',nm,filename)
            fprintf('%s %s maximum absolute discrepancy %.8g\n',nm,filename,max(delta,[],'all'))
        end

    end
end
fprintf('Output folder %s\n',out)
end
