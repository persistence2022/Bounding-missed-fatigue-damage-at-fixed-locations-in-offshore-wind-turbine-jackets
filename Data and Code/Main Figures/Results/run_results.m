function run_results(out)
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
c=struct('root',root,'figs',out);
rng(20261214,'twister')
makers={@fj_figproof,@fj_figannual,@fj_figfactor,@fj_figcost,@fj_figstates,@fj_figminimum,@fj_figlocal};
for j=1:numel(makers)
    id=string(j+2);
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
        assert(a==b,'Display data differ for %s %s',nm,filename)
    end
end
results_tables(root,out)
results_quantities(root,out)
fprintf('Output folder %s\n',out)
end
